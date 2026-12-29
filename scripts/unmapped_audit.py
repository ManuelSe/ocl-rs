"""Triage public signatures without a mapped call. No coverage credit is awarded."""

from collections import Counter, defaultdict, deque
import os
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET

import dispatch
import scope
from common import (
    Path,
    dump,
    jar,
    local,
    loads,
    output,
    pilot,
    read,
    require,
    sha,
    write,
)


# No upstream class is initialized. Retain the symbolic owner even for inherited
# methods. No rewrite of bridges, method handles or possible dispatch targets.
ASM = r"""
import java.util.jar.*;
import org.objectweb.asm.*;

class CallerIndex extends ClassVisitor {
    String owner;
    CallerIndex() { super(Opcodes.ASM9); }

    public void visit(int version, int access, String n, String sig, String parent, String[] faces) {
        owner = n.replace('/', '.');
    }

    public MethodVisitor visitMethod(int flags, String n, String desc, String sig, String[] ex) {
        String id = owner+"#"+n+desc;
        System.out.println("M\t"+id+"\t"+flags);
        return new MethodVisitor(Opcodes.ASM9) {
            public void visitMethodInsn(int op, String type, String name, String d, boolean iface) {
                System.out.println("E\t"+id+"\t"+op+"\t"+type.replace('/', '.')+"#"+name+d);
            }
        };
    }

    public static void main(String[] args) throws Exception {
        try (JarFile jar = new JarFile(args[0])) {
            var entries = jar.entries();
            while (entries.hasMoreElements()) {
                var entry = entries.nextElement();
                if (entry.getName().endsWith(".class"))
                    try (var in = jar.getInputStream(entry)) {
                        new ClassReader(in).accept(new CallerIndex(), ClassReader.SKIP_DEBUG);
                    }
            }
        }
    }
}
"""


def scan():
    deps = read(local / "build.json")["dependencies"]
    cp = (pilot / "target/cp").read_text().strip().split(os.pathsep)
    (asm,) = [Path(p) for p in cp if Path(p).name == "asm-9.7.1.jar"]
    require(sha(asm) == deps[asm.name], "ASM digest")
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "CallerIndex.java"
        path.write_text(ASM)
        return output("java", "-cp", asm, path, jar).splitlines()


OPCODES = {"182": "virtual", "183": "special", "184": "static", "185": "interface"}


def graph(lines):
    flags = {}
    edges = defaultdict(set)
    for line in lines:
        kind, caller, value, *rest = line.split("\t")
        if kind == "M":
            require(
                not rest and caller not in flags, "duplicate or invalid declaration"
            )
            flags[caller] = int(value)
        else:
            require(
                kind == "E" and caller in flags and value in OPCODES and len(rest) == 1,
                "unknown caller or invocation",
            )
            edges[caller].add((rest[0], OPCODES[value]))
    return flags, {
        caller: sorted(edge for edge in values if edge[0] in flags)
        for caller, values in edges.items()
    }


def paths(edges, roots):
    """Shortest symbolic call paths with deterministic tie handling."""
    queue = deque(sorted(roots))
    result = {key: [] for key in queue}
    while queue:
        caller = queue.popleft()
        for target, op in edges.get(caller, ()):
            if target not in result:
                result[target] = [*result[caller], (caller, op)]
                queue.append(target)
    return result


def counters(xml):
    data = {}
    for cls in xml.iter("class"):
        owner = cls.get("name").replace("/", ".")
        for method in cls.findall("method"):
            key = owner + "#" + method.get("name") + method.get("desc")
            require(key not in data, "duplicate counter " + key)
            counts = {}
            for row in method.findall("counter"):
                kind = row.get("type")
                covered, missed = int(row.get("covered")), int(row.get("missed"))
                require(
                    kind not in counts and min(covered, missed) >= 0, "invalid counter"
                )
                counts[kind] = (covered, missed)
            require(
                sum(counts.get("METHOD", ())) == 1
                and sum(counts.get("INSTRUCTION", ())) > 0
                and bool(counts["INSTRUCTION"][0]) == bool(counts["METHOD"][0]),
                "method counter",
            )
            data[key] = dict(
                entered=bool(counts["METHOD"][0]),
                branches=counts.get("BRANCH", (0, 0)),
                instructions=counts["INSTRUCTION"],
            )
    return data


def role(key, entry, flags, owner_kind):
    """Classify declarations without inferring an exclusion or alias."""
    name = key.split("#")[1]
    require(flags & 1, "nonpublic bytecode " + key)
    for bit, label in ((0x400, "abstract"), (0x100, "native"), (8, "static")):
        require(bool(bit & flags) == (label in entry["modifiers"]), "modifiers " + key)
    if flags & 0x400:
        return "abstract"
    if flags & 0x100:
        return "native"
    if entry["kind"] == "CONSTRUCTOR":
        return "implicitConstructor" if entry.get("implicit") else "constructor"
    if entry.get("implicit"):
        result = "L" + key.split("#")[0].replace(".", "/") + ";"
        require(
            owner_kind == "ENUM"
            and flags & 8
            and name in {"values()[" + result, "valueOf(Ljava/lang/String;)" + result},
            "unknown implicit method",
        )
        return "enumHelper"
    if flags & 8 and name == "main([Ljava/lang/String;)V":
        return "entryPoint"
    return "method"


def reconcile(inventory, tests, hits, table):
    """Rebuild every scope record before interpreting an empty call list."""
    expected = scope.targets(inventory, tests, hits)
    actual = {}
    for raw in table:
        row = loads(raw)
        key = row.pop("id")
        require(key not in actual, "duplicate scope record")
        actual[key] = row
    require(dump(expected) == dump(actual), "scope disagrees with inventory or calls")
    return {k: v for k, v in expected.items() if "calls" in v}


def classify(api, rows, index, data):
    flags, edges = index
    require(rows.keys() <= flags.keys(), "unknown class file member")
    mapped = {k for k, v in rows.items() if v["calls"]}
    reached = paths(edges, {k for k in mapped if rows[k]["entered"]})
    ctor = defaultdict(list)
    overloads = defaultdict(set)
    for key in reached:
        if "#<init>(" in key:
            ctor[key.split("#")[0]].append(key)
    for key in mapped:
        overloads[key.split("(")[0]].add(key)
    results = {}
    for key in sorted(rows.keys() - mapped):
        info = rows[key]
        owner = key.split("#")[0]
        entry = api[key]
        kind = role(key, entry, flags[key], api[owner]["kind"])
        measured = data.get(key)
        require(
            (measured is None) == (kind in {"abstract", "native", "enumHelper"}),
            "counter availability " + key,
        )
        require(
            (measured is not None and measured["entered"]) == info["entered"],
            "hit mismatch " + key,
        )
        state = "entered" if info["entered"] else "unentered"
        if measured is None:
            state = "noCounter"
        path = []
        if key in reached:
            via = "symbolic"
            path = reached[key]
        elif ctor[owner] and entry["kind"] == "METHOD" and not flags[key] & 8:
            # Construction only suggests a fixture. No edge to the requested
            # instance method was found, so end the path at the constructor.
            via = "constructor"
            target = min(ctor[owner], key=lambda k: (len(reached[k]), k))
            path = [*reached[target], (target, "ownerOnly")]
        else:
            via = "unresolved"
        item = dict(
            domain=info["domain"],
            component=info["component"],
            role=kind,
            access=info["declaringType"],
            state=state,
            via=via,
            source=entry["source"],
            line=entry.get("line"),
            path=path,
            mappedSiblings=sorted(overloads[key.split("(")[0]]),
        )
        if measured:
            for name in ("branches", "instructions"):
                covered, missed = measured[name]
                item[name] = dict(covered=covered, missed=missed)
        if path:
            root = path[0][0]
            item["rootTests"] = rows[root]["calls"]
        results[key] = item
    return results


def summarize(results):
    """Order by missed branches then missed instructions within comparable queues."""

    def order(key):
        row = results[key]
        return (
            -row.get("branches", {}).get("missed", 0),
            -row.get("instructions", {}).get("missed", 0),
            key,
        )

    counts = {}
    queues = {}
    for key in sorted(results, key=order):
        row = results[key]
        state = row["state"]
        counts.setdefault(state, {})
        for name in ("role", "domain", "via", "access"):
            counts[state].setdefault(name, Counter())[row[name]] += 1
        queues.setdefault(row["domain"], {}).setdefault(state, []).append(key)
    return dict(total=len(results), counts=counts, queues=queues, targets=results)


def capture():
    calls, hits, measured, receipt = dispatch.inputs()
    require(
        receipt["outputs"]["scope.json"] == sha(local / "scope.json"), "stale scope"
    )
    inventory = read("inventory/generated.json")
    with (local / "api-scope.jsonl").open() as table:
        rows = reconcile(inventory, read("inventory/test-api.json"), hits, table)
    require(calls.keys() == rows.keys(), "missing callables")
    data = counters(ET.parse(local / "jacoco.xml"))
    require(data.keys() == measured, "missing measurements")
    results = classify(inventory["api"], rows, graph(scan()), data)
    require(
        results.keys() == {k for k, v in calls.items() if not v}, "unmapped set changed"
    )
    return dict(receipt=receipt, **summarize(results))


if __name__ == "__main__":
    report = capture()
    write(local / "unmapped-audit.json", report)
    print(
        report["total"],
        {k: sum(v["role"].values()) for k, v in report["counts"].items()},
    )
