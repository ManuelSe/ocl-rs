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
