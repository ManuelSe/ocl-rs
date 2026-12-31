# Checking a validation run

Run these commands sequentially after setup and review-input preparation.

```sh
python3 scripts/project.py verify
python3 scripts/project.py coverage-java
python3 scripts/project.py mutation-java
python3 scripts/project.py evidence-java
```

Each measured command removes its last completion record and the aggregate
before building. It only writes a new record after a successful run against
unchanged inputs. The inputs include the upstream commit, JAR, build
metadata, packaged resources, validation sources, comparator scripts, cases,
contracts, inventory and benchmark definitions. The candidate review
index must match disk at collection. A failed command leaves its
corresponding record absent.

Collection recomputes the file digests and rejects incomplete stages,
missing controls, a changed call map or mixed input versions. It checks
the JUnit list against the declared mapping and keeps the two runner
entry points separate. The verify record includes the
[second run with proposed expectations](correction-checks.md). Removing
its report is one of seven negative controls on the stage receipts. The coverage record includes the full JaCoCo XML,
the [per-signature table](scope.md), aggregate method entry and coverage
counts. Each domain mutation must have a passing witness. The six graph
mutants use state-trace predicates. See [mutation checks](mutations.md).

The resulting `reports/local/run-evidence.json` lists the stage bindings,
the pending issues, targeted mutations by owner group and the missing
gate requirements. Non-scheduled CI retains these files and the underlying
reports in the java-evidence artifact for 14 days.

This is a consistency check for local execution. Digests do not establish
who performed a run, the scientific adequacy of the tests or independence
of a review. The larger corpora, benchmarks, upstream comparison builds
and release approvals remain separate. No record grants permission to port.

## Failure trials

The first integrated run rejected a missing verification record. It
succeeded after the documentation link was restored and verification ran
again. An edit to the bound inputs then caused the earlier records to be
rejected. In a separate scratch copy, each of seven changed reports was
given a fresh digest before collection. The changes included an empty
unentered list, impossible domain totals, a substituted witness, a changed
graph mutant, missing signature rows, zero method entry and an empty class
summary. All seven failed. Restoring the original reports restored success.

## Coverage JVMs

[Hosted run 52931126256](https://github.com/ManuelSe/ocl-rs/actions/runs/52931126256)
at 6f9be39 timed out in the instrumented Surefire fork before an
evidence artifact could be uploaded. The ordinary tests had passed.
For both ordinary verification and coverage, sort the ordinary test classes by filename, distribute
whole classes round-robin over three successive forks and keep the
exception-trace group in its own fork. During local verification of the carbonyl panel, the initial
ordinary test fork exceeded its 120 second limit. Use identical
partitions in both modes. Each fork retains the 120 second limit.

Clear prior reports before the first fork. Compare the cumulative XML
filenames against the selected classes after each invocation. Reject
empty groups, repeated selections, missing or unexpected classes. The
existing test index then requires every test method exactly once,
without failures or skips. Initialize JaCoCo once and combine the
execution data, including the child sessions, before measuring.
The separate per-method panel checks execution-order sensitivity.

For 3,272 tests the split and unsplit local captures produced identical
JUnit, reach and scope JSON. Compare the JaCoCo XML by package, file
and line number. All 116,738 lines had the same covered and missed
instruction and branch counts. JVM session identifiers and times differ.
