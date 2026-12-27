"""List plausible implementation owners for explicit declarations without method hits."""

from collections import Counter, defaultdict
from functools import cache
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET

from review import digest, inputs as review_inputs
from common import jar, loads, local, lock, output, pilot, read, require, sha

# Read exact JVM descriptors, including return types. Only inspect calls inside
# compiler-generated bridges. No upstream class needs to be loaded or initialized.
ASM = r"""
import java.util.jar.*;
import org.objectweb.asm.*;

class DispatchIndex extends ClassVisitor {
    String owner;
    DispatchIndex() { super(Opcodes.ASM9); }
    static String name(String internal) { return internal.replace('/', '.'); }

    public void visit(int version, int access, String n, String sig, String parent, String[] faces) {
        owner = name(n);
        System.out.println("C\t"+owner+"\t"+access+"\t"+name(parent == null ? "" : parent)
                           +"\t"+name(String.join(",", faces)));
    }

    public MethodVisitor visitMethod(int flags, String n, String desc, String sig, String[] ex) {
        if ((flags & Opcodes.ACC_PUBLIC) == 0) return null;
        String id = owner+"#"+n+desc;
        System.out.println("M\t"+id+"\t"+flags);
        if ((flags & Opcodes.ACC_BRIDGE) == 0) return null;
        return new MethodVisitor(Opcodes.ASM9) {
            public void visitMethodInsn(int op, String type, String called, String d, boolean iface) {
                if ((op == Opcodes.INVOKEVIRTUAL || op == Opcodes.INVOKEINTERFACE) && n.equals(called))
                    System.out.println("B\t"+id+"\t"+name(type)+"#"+called+d);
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
                        new ClassReader(in).accept(new DispatchIndex(), ClassReader.SKIP_DEBUG);
                    }
            }
        }
    }
}
"""
ABSTRACT, INTERFACE, ENUM, STATIC, BRIDGE = 0x400, 0x200, 0x4000, 8, 0x40


def scan():
    deps = read(local / "build.json")["dependencies"]
    cp = (pilot / "target/cp").read_text().strip().split(os.pathsep)
    (asm,) = [Path(p) for p in cp if Path(p).name == "asm-9.7.1.jar"]
    require(sha(asm) == deps[asm.name], "ASM digest")
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "DispatchIndex.java"
        path.write_text(ASM)
        return output("java", "-cp", asm, path, jar).splitlines()


class Hierarchy:
    def __init__(self, lines):
        self.flags, self.parents, self.faces = {}, {}, {}
        self.bridges = defaultdict(list)
        for line in lines:
            kind, key, value, *extra = line.split("\t")
            if kind == "B":
                self.bridges[key].append(value)
                continue
            require(key not in self.flags, "duplicate classfile member " + key)
            self.flags[key] = int(value)
            if kind == "C":
                self.parents[key] = extra[0]
                self.faces[key] = (
                    tuple(filter(None, extra[1].split(","))) if len(extra) > 1 else ()
                )

    @cache
    def ancestors(self, owner):
        if owner not in self.parents:
            return frozenset()
        return frozenset([owner]).union(
            *(self.ancestors(p) for p in (self.parents[owner], *self.faces[owner]))
        )

    def body(self, receiver, signature):
        # Restrict the search to concrete public class methods in this JAR.
        # Do not guess a default method, external superclass or unusual bridge.
        via = []
        while True:
            owner = receiver
            while owner in self.parents:
                key = owner + "#" + signature
                if key in self.flags:
                    break
                owner = self.parents[owner]
            else:
                return None
            if self.flags[key] & (STATIC | ABSTRACT):
                return None
            if not self.flags[key] & BRIDGE:
                return key, tuple(via)
            if key in via or len(self.bridges[key]) != 1:
                return None
            via.append(key)
            target, signature = self.bridges[key][0].split("#")
            if target not in self.ancestors(receiver):
                return None

    def candidates(self, declaration):
        api, signature = declaration.split("#")
        for receiver in sorted(self.parents):
            if self.flags[receiver] & (ABSTRACT | INTERFACE):
                continue
            if api in self.ancestors(receiver):
                yield receiver, self.body(receiver, signature)


def inputs():
    receipt = read(local / "completed-coverage-java.json")
    require(
        receipt["command"] == "coverage-java"
        and receipt["binding"]["inputs"] == digest(review_inputs())
        and receipt["binding"]["build"] == digest(read(local / "build.json"))
        and receipt["binding"]["jar"] == sha(jar)
        and receipt["binding"]["pin"] == lock["sha"],
        "coverage binding",
    )
    for name in ("api-scope.jsonl", "unentered.json", "jacoco.xml"):
        require(receipt["outputs"][name] == sha(local / name), "stale " + name)
    calls = {}
    missing = []
    hits, measured = set(), set()
    for cls in ET.parse(local / "jacoco.xml").iter("class"):
        owner = cls.get("name").replace("/", ".")
        for method in cls.findall("method"):
            counter = method.find("counter[@type='METHOD']")
            if counter is not None:
                key = owner + "#" + method.get("name") + method.get("desc")
                measured.add(key)
                if int(counter.get("covered")):
                    hits.add(key)
    for line in (local / "api-scope.jsonl").read_text().splitlines():
        row = loads(line)
        if "calls" in row:
            key = row["id"]
            require(
                key not in calls and (key in hits) == row["entered"],
                "scope mismatch " + key,
            )
            calls[key] = set(row["calls"])
            if key not in hits:
                missing.append(key)
    require(sorted(missing) == read(local / "unentered.json"), "unentered mismatch")
    return calls, hits, measured, receipt


def report(index, calls, hits, measured):
    constructors = defaultdict(set)
    for method, roots in calls.items():
        if "#<init>(" in method:
            constructors[method.split("#")[0]].update(roots)
    rows = {}
    for key in sorted(k for k in calls if calls[k] and k not in hits):
        owner, signature = key.split("#")
        row = rows[key] = dict(roots=sorted(calls[key]), method_counter=key in measured)
        if not index.flags[key] & ABSTRACT:
            enum = (
                index.flags[owner] & ENUM
                and index.flags[key] & STATIC
                and signature in (
                    "values()[L" + owner.replace(".", "/") + ";",
                    "valueOf(Ljava/lang/String;)L" + owner.replace(".", "/") + ";",
                )
            )
            row["kind"] = "concrete"
            if enum:
                row["kind"] = "enum-values" if signature.startswith("values(") else "enum-valueOf"
            continue
        row["kind"] = (
            "interface" if index.flags[owner] & INTERFACE else "abstract-class"
        )
        candidates = defaultdict(list)
        unresolved = []
        for receiver, path in index.candidates(key):
            if path is None:
                unresolved.append(receiver)
            else:
                candidates[path].append(receiver)
        row["unresolved"] = unresolved
        row["candidates"] = [
            dict(
                body=body,
                bridges=list(bridges),
                receivers=receivers,
                counter=body in measured,
                entered=body in hits,
                constructor_roots={
                    receiver: sorted(overlap)
                    for receiver in receivers
                    if (overlap := calls[key] & constructors[receiver])
                },
                common_roots=sorted(calls[key] & calls.get(body, set())),
            )
            for (body, bridges), receivers in sorted(candidates.items())
        ]
    return rows


def controls():
    # Inline classfile records. D inherits a bridge but overrides its typed target.
    records = [
        "C I 1537 Object",
        "M I#f()LObject; 1025",
        "C Base 1025 Object I",
        "M Base#f()LObject; 4161",
        "B Base#f()LObject; Base#f()LT;",
        "M Base#f()LT; 1",
        "C C 1 Base",
        "C D 1 Base",
        "M D#f()LT; 1",
        "C E 1 Base",
        "M E#f(I)LT; 1",
        "C Other 1 Object",
        "M Other#f()LObject; 1",
        "C Missing 1 External I",
    ]
    records.extend(
        ["C Mode 16385 Object", "M Mode#values()[LMode; 9", "M C#copy()LC; 1"]
    )
    lookup = "Mode#valueOf(Ljava/lang/String;)LMode;"
    records.extend(["M " + lookup + " 9", "M Mode#valueOf(I)LMode; 9"])
    index = Hierarchy(line.replace(" ", "\t") for line in records)
    key = "I#f()LObject;"
    calls = {key: {"test"}, "D#f()LT;": {"other"}, "D#<init>()V": {"test"}}
    hits = {"Other#f()LObject;", "D#f()LT;", "D#<init>()V", "E#f(I)LT;"}
    enum, concrete = "Mode#values()[LMode;", "C#copy()LC;"
    calls[lookup] = {"test"}
    calls["Mode#valueOf(I)LMode;"] = {"test"}
    calls[enum], calls[concrete] = {"test"}, {"test"}
    rows = report(index, calls, hits, hits | {concrete})
    require(
        rows[enum]["kind"] == "enum-values"
        and rows[lookup]["kind"] == "enum-valueOf"
        and rows["Mode#valueOf(I)LMode;"]["kind"] == "concrete"
        and not rows[enum]["method_counter"]
        and rows[concrete]["kind"] == "concrete"
        and rows[concrete]["method_counter"],
        "missing and zero counter control",
    )
    row = rows[key]
    require(row["unresolved"] == ["Missing"], "external base control")
    inherited, override = row["candidates"]
    require(
        inherited["receivers"] == ["C", "E"]
        and not inherited["entered"]
        and inherited["body"] == "Base#f()LT;",
        "overload or unrelated method",
    )
    require(
        override["receivers"] == ["D"]
        and override["entered"]
        and override["bridges"] == ["Base#f()LObject;"]
        and override["constructor_roots"] == {"D": ["test"]}
        and not override["common_roots"],
        "bridge and common root control",
    )

    index.bridges["Base#f()LObject;"].append("Base#f()LT;")
    require(index.body("D", "f()LObject;") is None, "ambiguous bridge")


def main():
    controls()
    calls, hits, measured, receipt = inputs()
    rows = report(Hierarchy(scan()), calls, hits, measured)
    abstract = [row for row in rows.values() if "candidates" in row]
    bodies = [c for row in abstract for c in row["candidates"]]
    entries = [c for c in bodies if c["entered"]]
    summary = dict(
        kinds=Counter(row["kind"] for row in rows.values()),
        declarations_with_hit_candidate=sum(
            any(c["entered"] for c in r["candidates"]) for r in abstract
        ),
        receiver_pairs=sum(len(c["receivers"]) for c in bodies),
        distinct_bodies=len({c["body"] for c in bodies}),
        counter_bodies=len({c["body"] for c in bodies if c["counter"]}),
        common_root_hit_bodies=len({c["body"] for c in entries if c["common_roots"]}),
        constructor_root_hit_bodies=len(
            {c["body"] for c in entries if c["constructor_roots"]}
        ),
        distinct_hit_bodies=len({c["body"] for c in entries}),
        bridge_hit_bodies=len({c["body"] for c in entries if c["bridges"]}),
        unresolved_pairs=sum(len(r["unresolved"]) for r in abstract),
    )
    print(
        json.dumps(
            dict(summary=summary, targets=rows, coverage=receipt),
            indent=2,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
