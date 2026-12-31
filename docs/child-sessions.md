# Child process attribution

The [suite coverage](child-coverage.md) merges execution within the
whole run. The [test windows](method-panel.md) narrow that to one JUnit
method. A remaining problem is static attribution. Java's compiler does
not connect a command line containing a class name with that class's
main method. Test helpers may also serve multiple launch modes.

## Reproduction

Use the project environment after a completed pilot build. Avoid a
concurrent rebuild of the same target directory.

```sh
python3 scripts/test_child_sessions.py
python3 scripts/child_sessions.py
cp reports/local/child-sessions.json reports/local/first-child-sessions.json
python3 scripts/child_sessions.py
cmp reports/local/first-child-sessions.json reports/local/child-sessions.json
```

[ForkCalls](../validation/differential/ForkCalls.java) uses the existing
Java compiler scanner, starting at each main entry point in the test
classes that launch ChildJvm. [ForkWindows](../validation/differential/ForkWindows.java)
runs their test methods serially with one or two processors visible to the
parent, in forward and reverse selection order. Test-specific child CPU
options stay in effect. An opt-in test property directs each child to
its own execution file in a temporary directory. Its filename includes
the invoking test and the actual main class from the argument vector.
Normal tests and coverage captures do not use this session option.

Require a single session per file. Analyze against the original JAR
and match by owner plus the full JVM method descriptor. Keep each
child's matched calls separate. Require the same multiset of programs
and matches in each order at the same processor setting. The identity
of the test triggering cached work can change, so retain both lists.
Controls damage the settings, launch counts, test names, owners and hits.
The report includes no temporary paths, random filenames or molecule data.

## Observations

The 108 tests in 14 classes use 16 child entry points. One visible CPU
gave 35 launches per order and 94 distinct matched signatures. Two CPUs
gave 33 launches and 90 signatures. KnnOrderTest invokes its own main
directly when the parent has at least two processors. Otherwise it
launches two children with two processors each. All program entry points
were observed across the four runs.

Seven matched signatures were absent from the aggregate static map.
Six belong to ChemicalSpaceCreator, its constructor, four setters and
create. The seventh is FractalDimensionMoleculeMain.main. Their host
tests check [library roles](library-roles.md), generated chemical spaces
and the command-line output. This supplemental attribution does not
modify the official numerator.

Five references lacked a hit within their program even with one visible
CPU. Byte vector range generation, the locale-dependent file reader and
the one-processor similarity pool all exercise existing failure paths.
A throw before the first probe and a call skipped after a throw can both
yield no match. A match can also originate in a nested library call.
These are limits of entry attribution.

## Cold classifier launches

In a shared JVM the first call to ReactionClassifierTest.observed
populates a static map by launching a child. Seven methods use this
map. A second test querying a different key can have no execution hits
for calls that were made to prepare its data. The process is necessary
because the classifier writes a diagnostic file to its working directory.

Select each of the eight tests in this class in a fresh parent. With
one and two processors, each of the seven consumers launched a child
that entered all 15 statically referenced signatures. The eighth test,
freshFailure, checks its classifier directly and produced no child in
either run. This accounts for 105 test and signature pairs deferred in
the shared [panel](method-panel.md). The ordinary run still credits only
the actual launching test. This experiment does not show that each
assertion covers all the paths taken to build the map.

To reproduce after the full coverage run, use Python with assertions
enabled and the generated classpath. Keep the project build directory
stable during this check. Each process has a separate temporary folder.

```python
import json
import os
from pathlib import Path
import subprocess
import tempfile

pilot = Path("validation/java")
index = json.loads(Path("inventory/test-api.json").read_text())
names = sorted(n for n in index if n.startswith("ReactionClassifierTest."))
assert len(names) == 8
deps = (pilot / "target/cp").read_text().strip().split(os.pathsep)
cli = Path(".cache/org.jacoco.cli-0.8.13-nodeps.jar").resolve()
source = pilot / "src/test/java"
with tempfile.TemporaryDirectory() as tmp:
    cp = os.pathsep.join([tmp, *deps, str(cli)])
    subprocess.run(["javac", "-proc:none", "-cp", cp, "-d", tmp,
                    source / "ChildJvm.java", source / "ReactionClassifierTest.java",
                    "validation/differential/ForkWindows.java"], check=True)
    plan, targets, results = [Path(tmp) / s for s in ("plan", "targets", "results")]
    targets.write_text("\n".join(sorted({k.split("#")[0] for n in names for k in index[n]})))
    cold = {}
    for cpus in [1, 2]:
        for i, name in enumerate(names):
            plan.write_text(name + "\n")
            folder = Path(tmp) / f"sessions-{cpus}-{i}"
            subprocess.run(["java", "-ea", f"-XX:ActiveProcessorCount={cpus}", "-cp", cp,
                            "ForkWindows", plan, folder, deps[0], targets, results],
                           check=True, cwd=pilot)
            rows = json.loads(results.read_text())
            if name == "ReactionClassifierTest.freshFailure":
                assert rows == []
                continue
            row, = rows
            assert row["test"] == name and row["owner"] == "ReactionClassifierTest"
            hits = sorted(set(row["hits"]).intersection(index[name]))
            if cpus == 1:
                cold[name] = hits
            else:
                assert cold[name] == hits
    assert len(cold) == 7
    assert all(set(hits) == set(index[n]) and len(hits) == 15 for n, hits in cold.items())
    print(sum(map(len, cold.values())), "paired child calls per processor setting")
```

## December 31 replay

At 1771ac6 the panel contained 116 tests and 21 child entry points.
With one visible processor each order produced 43 launches and 104
distinct matching signatures. With two, each produced 41 launches and
100 signatures. The same seven child-only signatures remained. The
respective six and fifteen unobserved program and method pairs remain
outside the positive evidence.
