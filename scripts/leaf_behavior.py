"""Exact checks on MMFF row and pair keys and opaque prediction detail entries."""

import argparse
from collections import Counter
import hashlib
import itertools
import os
from subprocess import PIPE
from tempfile import TemporaryDirectory

from common import Path, jar, local, lock, output, pilot, read, require, run, sha, up, write

PROBE = Path("validation/differential/LeafBehavior.java")
MIN, MAX = -(1 << 31), (1 << 31) - 1
CHEM = "com.actelion.research.chem."
ROW = CHEM + "forcefield.mmff.PeriodicTable"
PAIR = CHEM + "forcefield.mmff.SortedPair"
LIST = CHEM + "prediction.ParameterizedStringList"
TESTS = {
    ROW: ("BoundaryAuditTest.parameterRows", ["row(I)I", "rowtm(I)I"]),
    PAIR: ("ElectrostaticTest.pairKeys", [
        "<init>(II)V", "equals(Ljava/lang/Object;)Z", "hashCode()I",
        f"compareTo(L{PAIR.replace('.', '/')};)I", "toString()Ljava/lang/String;",
    ]),
    LIST: ("LookupPanelTest.orderedPredictionDetails", [
        "<init>()V", "add(Ljava/lang/String;I)V", "getSize()I",
        "getStringAt(I)Ljava/lang/String;", "getStringTypeAt(I)I",
    ]),
}


def methods():
    inventory = read("inventory/test-api.json")
    result = {}
    for owner, (test, names) in TESTS.items():
        keys = sorted(owner + "#" + name for name in names)
        require(set(keys) <= set(inventory[test]), "missing calls in " + test)
        result[test] = keys
    return result


def periods():
    # First five IUPAC periods, split into s, d and p blocks. The MMFF
    # factor of ten includes the entire d block, including zinc and cadmium.
    index = 0
    for period, groups in enumerate([(2, 0, 0), (2, 0, 6), (2, 0, 6),
                                     (2, 10, 6), (2, 10, 6)], 1):
        for block, size in zip("sdp", groups):
            for _ in range(size):
                index += 1
                hl = 0 if index == 1 else period * (10 if block == "d" else 1)
                yield index, period - 1, hl
    for index in [*range(55, 119), -1, 0, MIN, MAX]:
        yield index, 0, 0


def external():
    # Optional Linux wheel diagnostic. Use the exported C++ scalar functions
    # from this one release, never a guessed function address or a system MMFF.
    import ctypes
    import rdkit
    from rdkit.Chem import AllChem  # Load the wheel's runtime dependencies first.

    require(rdkit.__version__ == "2025.09.3", "expected RDKit 2025.09.3")
    libs = Path(rdkit.__file__).resolve().parent.parent / "rdkit.libs"
    library, = libs.glob("libRDKitForceFieldHelpers-*.so.1")
    handle = ctypes.CDLL(str(library))
    funcs = [handle._ZN5RDKit4MMFF19getPeriodicTableRowEi,
             handle._ZN5RDKit4MMFF21getPeriodicTableRowHLEi]
    for func in funcs:
        func.argtypes = [ctypes.c_int]
        func.restype = ctypes.c_uint
    observed = [(z, funcs[0](z), funcs[1](z)) for z, _, _ in periods()]
    require(observed == list(periods()), "RDKit period comparison")
    return dict(rdkit=rdkit.__version__, library=sha(library), inputs=len(observed))


def pair_cases():
    values = [MIN, MIN + 1, -65536, -1, 0, 1, 65535, MAX - 1, MAX]
    keys = list(itertools.product(values, repeat=2))
    for x, y in keys:
        a, b = sorted((x, y), reverse=True)
        yield f"pair {x} {y}", f"{a} {b} {a},{b} {x ^ y} true true"
        for z, w in keys:
            other = tuple(sorted((z, w), reverse=True))
            sign = int((a, b) > other) - int((a, b) < other)
            yield f"compare {x} {y} {z} {w}", f"{str(sign == 0).lower()} {sign} {sign}"
    yield "null 1 2", "NullPointerException"
    yield "erasedNull 1 2", "NullPointerException"
    yield "wrong 1 2", "ClassCastException"
    # Each family has one hash. Replace every entry through its reversed key.
    families = [(i, i) for i in range(64)] + [(i, ~i) for i in range(64)]
    for i, (x, y) in enumerate(families):
        yield f"put {x} {y} {i}", f"null {i + 1} null {i + 1}"
    for i, (x, y) in enumerate(families):
        yield f"put {y} {x} {-i-1}", f"{i} {len(families)} {i} {len(families)}"
    for i, (x, y) in enumerate(families):
        yield f"get {x} {y}", f"{-i-1} {-i-1}"
    yield "get 100 100", "null null"


def list_cases():
    for value, name in enumerate(["IDCode", "Text", "Double"], 1):
        yield f"tag 0 cStringType{name}", str(value)
    lists = [[], []]

    def boundaries(i):
        n = len(lists[i])
        for index in [MIN, -1, n, MAX]:
            for op in ("text", "type"):
                yield f"{op} {i} {index}", "IndexOutOfBoundsException"
        yield f"size {i}", str(n)

    for i in range(2):
        yield from boundaries(i)
    # '+' means a sequence of literal UTF-16 units. '-' is a null reference.
    entries = ["-", "+", "+0000", "+d800", "+dc00", "+d83dde80", "+00e9",
               "+00650301", "+0031", "+0031", "-"]
    inputs = [(text, tag) for tag in [MIN, -1, 0, 1, 2, 3, MAX] for text in entries]
    inputs.extend(("+" + "".join(f"{n:04x}" for n in range(base, base+1024)), base)
                  for base in range(0, 65536, 1024))
    for k, (text, tag) in enumerate(inputs):
        i = k % 2
        index = len(lists[i])
        lists[i].append((text, tag))
        yield f"add {i} {tag} {text}", str(index + 1)
        yield f"size {1-i}", str(len(lists[1-i]))
        yield f"text {i} {index}", text
        yield f"type {i} {index}", str(tag)
    for i in range(2):
        yield from boundaries(i)
        for index in reversed(range(len(lists[i]))):
            text, tag = lists[i][index]
            yield f"type {i} {index}", str(tag)
            yield f"text {i} {index}", text


def cases():
    for z, row, hl in periods():
        yield f"row {z}", f"{row} {hl}"
    yield from pair_cases()
    yield from list_cases()


# Each replacement must be rejected by a semantic comparison of a specific
# operation, never just by a compilation failure, exit status or missing line.
MUTANTS = {
    "period-end": (ROW, "ano < 55", "ano < 54", "row"),
    "helium-comment": (ROW, "row = 1;", "row = 2;", "row"),
    "zinc-lost": (ROW, "ano <= 30", "ano < 30", "row"),
    "gallium-included": (ROW, "ano <= 30", "ano <= 31", "row"),
    "cadmium-lost": (ROW, "ano <= 48", "ano < 48", "row"),
    "indium-included": (ROW, "ano <= 48", "ano <= 49", "row"),
    "compare-overflow": (PAIR, "if (a > that.a)", "if (a - that.a > 0)", "compare"),
    "compare-second": (PAIR, "if (b > that.b)", "if (b > that.b + 1)", "compare"),
    "equality": (PAIR, "a == that.a && b == that.b", "a == that.a", "compare"),
    "xor": (PAIR, "^ Integer.hashCode(b)", "| Integer.hashCode(b)", "pair"),
    "delimiter": (PAIR, 'a+","+b', 'a+" "+b', "pair"),
    "text-constant": (LIST, "cStringTypeText = 2", "cStringTypeText = 3", "tag"),
    "text-index": (LIST, "mList.get(i).mString", "mList.get(Math.max(0,i)).mString", "text"),
    "tag-index": (LIST, "mList.get(i).mType", "mList.get(Math.max(0,i)).mType", "type"),
    "signed-tag": (LIST, "mType = t;", "mType = (short)t;", "type"),
    "null-text": (LIST, "mString = s;", 'mString = s == null ? "" : s;', "text"),
    "repair-surrogates": (LIST, "mString = s;",
        "mString = s == null ? null : s.replace((char)0xd800, '?');", "text"),
    "shared-storage": (LIST, "private ArrayList", "private static ArrayList", "size"),
}


def differences(schedule, raw):
    lines = raw.decode("ascii").splitlines()
    require(len(lines) == len(schedule), "record count")
    failures = []
    for number, ((case, expected), observed) in enumerate(zip(schedule, lines)):
        key, result = observed.split("\t")
        require(result, f"missing result at {number}")
        require(case == key, f"out of order at {number}")
        if result != expected:
            failures.append(number)
    return failures


def capture(build, library, data, classes=None):
    cp = [build, library] if classes is None else [classes, build, library]
    return run("java", "-ea", "-Xmx256m", "-cp", os.pathsep.join(map(str, cp)),
               "LeafBehavior", input=data, stdout=PIPE, timeout=30).stdout


def junit_replay(build, library, cwd):
    # Keep the original test bytecode the same on every mutation, including
    # compile-time constants. Only the temporary owner class changes.
    selected = sorted([*(test for test, _ in TESTS.values()),
                       "BoundaryAuditTest.pairIdentityAndOrdering",
                       "ElectrostaticTest.graphSeparation",
                       "MmffDefaultsAuditTest.empiricalBonds",
                       "MmffDefaultsAuditTest.allStretchBendDefaults",
                       "MmffDefaultsAuditTest.periodOrderAndMissingKeys"])
    names = build / "selected"
    names.write_text("".join(test + "\n" for test in selected))
    deps = (cwd / "target/cp").read_text().strip().split(os.pathsep)
    require(Path(deps[0]).resolve() == library.resolve(), "unexpected test dependency")
    cp = os.pathsep.join([str(build), str(library.resolve()), *deps[1:]])
    sources = [Path("validation/deviations/Challenge.java"),
               pilot / "src/main/java/Runner.java", pilot / "src/main/java/StateTrace.java",
               pilot / "src/test/java/MechanicsTest.java"]
    sources.extend(sorted({pilot / "src/test/java" / (test.split(".")[0] + ".java")
                           for test in selected}))
    run("javac", "-proc:none", "-encoding", "UTF-8", "-cp", cp, "-d", build, *sources, timeout=60)

    def replay(folder):
        result = folder / "junit.json"
        run("java", "-ea", "-cp", str(folder) + os.pathsep + cp,
            "Challenge", names, result, cwd=cwd, timeout=60)
        outcomes = read(result)
        require(sorted(outcomes) == selected, "missing JUnit outcome")
        failures = {test: detail for test, detail in outcomes.items() if detail != "pass"}
        require(all(detail.startswith("org.opentest4j.AssertionFailedError ")
                    for detail in failures.values()), "unexpected JUnit failure")
        return failures

    return replay, dict(tests=selected, sources={path.name: sha(path) for path in sources})


def mutations(build, library, source, schedule, data, replay):
    owners = {}
    for owner in TESTS:
        name = "src/main/java/" + owner.replace(".", "/") + ".java"
        content = (source / name).read_bytes()
        original = run("git", "-C", source, "show", lock["sha"] + ":" + name, stdout=PIPE).stdout
        require(content == original, "source drift " + owner)
        owners[owner] = content.decode("utf-8")
    results = {}
    for name in ["clean", *MUTANTS]:
        folder = build / name
        folder.mkdir()
        subset = owners
        if name != "clean":
            owner, old, new, op = MUTANTS[name]
            require(owners[owner].count(old) == 1, "mutation target " + name)
            subset = {owner: owners[owner].replace(old, new)}
        for owner, content in subset.items():
            (folder / (owner.rsplit(".", 1)[1] + ".java")).write_text(content)
        run("javac", "-proc:none", "--release", "8", "-Xlint:-options", "-d", folder,
            *sorted(folder.glob("*.java")), timeout=30)
        raw = capture(build, library, data, folder)
        failures = differences(schedule, raw)
        junit = replay(folder) if replay else None
        if name == "clean":
            require(not failures and not junit, "unmodified sources differ")
        else:
            require(failures and schedule[failures[0]][0].split()[0] == op, "survived " + name)
            results[name] = dict(record=failures[0], operation=op, differences=len(failures))
            if replay:
                results[name]["junitFailures"] = junit
    return results


def study(library=jar, source=up, rdkit=False, junit=None):
    require(sha(library) == read("reports/domain-mutations.json")["jar"], "reference JAR")
    require(output("git", "-C", source, "rev-parse", "HEAD") == lock["sha"], "wrong revision")
    schedule = list(cases())
    data = "".join(key + "\n" for key, _ in schedule).encode("ascii")
    report = dict(pin=lock["sha"], jar=sha(library), probe=sha(PROBE), driver=sha(__file__),
                  calls=methods(), inputs=hashlib.sha256(data).hexdigest(),
                  operations=Counter(key.split()[0] for key, _ in schedule))
    if rdkit:
        report["external"] = external()
    destination = local / "leaf-behavior"
    destination.mkdir(parents=True, exist_ok=True)
    (destination / "inputs.txt").write_bytes(data)
    with TemporaryDirectory() as scratch:
        build = Path(scratch)
        run("javac", "-proc:none", "-cp", library, "-d", build, PROBE, timeout=30)
        first = capture(build, library, data)
        second = capture(build, library, data)
        (destination / "first.tsv").write_bytes(first)
        (destination / "second.tsv").write_bytes(second)
        require(first == second, "different replay")
        mismatches = differences(schedule, first)
        require(not mismatches, f"different result at {mismatches[:3]}")
        report["capture"] = hashlib.sha256(first).hexdigest()
        replay = None
        if junit:
            replay, report["junit"] = junit_replay(build, library, junit)
            require(not replay(build), "failed baseline JUnit tests")
        report["mutants"] = mutations(build, library, source, schedule, data, replay)
    write(local / "leaf-behavior.json", report)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--rdkit", action="store_true")
    parser.add_argument("--junit", action="store_true")
    args = parser.parse_args()
    result = study(rdkit=args.rdkit, junit=pilot if args.junit else None)
    print(sum(result["operations"].values()), "observations in each JVM,",
          len(result["mutants"]), "mutations detected")
