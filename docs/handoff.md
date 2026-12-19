# Java Reference Validation 1.0 · 2026-12-19

**Rust CLOSED.** The first molecular state and identity workstream exercises
the requested matrix. Scientific acceptance remains open. Keep both
[discrepancies](../validation/deviations/open.json) visible. See the
[dashboard](dashboard.md), [decisions](decisions.md) and
[Bootstrap handoff](bootstrap-handoff.md).

## Reproduce

Use Linux x86_64, Python 3.12.3, Git 2.43.0, Maven 3.9.9, JDK 21.0.10 and
OpenChemLib 2026.12.1 at 8b796f0e9e24d0e216baf42419806ed62f863ccf.
Setup and coverage need network access for missing development dependencies.

```sh
python3 scripts/project.py setup
python3 scripts/project.py verify
python3 scripts/project.py coverage-java
python3 scripts/project.py mutation-java
python3 scripts/project.py status
```

Verify compares two fresh captures with each other and provisional files.
Candidate directories, provenance, JUnit summaries, JaCoCo XML and mutation
results live under reports/local. The original pilot digest remains
52a924a3e4d9628efab55d9dd83c32e00698761c281a58527cc24d34a9bf3ec8.
New state trace SHA-256 is
f088eb2d8faf7f28143c64daf645c82d44b239b19ab765da0a7d4e7920d81c7a.
Read [the replay protocol](state-traces.md) before proposing any reference change.

## Findings and limits

43 JUnit tests, 36 pilot cases, 52 state sequences, 78 frames, 110 field
assertions across both suites and 29 identity relations. No skipped tests.
Both stale identity characterizations pass by reproducing the discrepancy.
[Graph evidence](graph.md) pairs them with fresh reconstruction and correct
science. Neither discrepancy has been approved. Unexpected fixes require
review too. Preserve the permissive trailing parenthesis observation.
No hosted CI, human sign-off, large held-out corpus or native work.
All results are local. See [gate record](../validation/gate.json).

## Next eligible work

1. Check [graph-001 · PR 188](https://github.com/Actelion/openchemlib/pull/188)
   and [graph-002 · PR 189](https://github.com/Actelion/openchemlib/pull/189)
   at each upstream review. Both were open on 2026-12-19. If merged, record
   the merge SHA and rerun both pinned and fixed regressions before updating evidence.
2. Extend stereo and serialization to atropisomeric axes, complex CIP ties,
   query features and lossless V2000/V3000 and SDF round trips.
3. Reproduce issue 183 and PR 184 on historical builds and compare independently
   justified pre-minimization geometry bounds. Keep the reference lock unchanged.

## Local reproduction record

At cfa3452 a disposable clean clone initialized the pinned submodule from
the local Git object store and reused the Maven dependency download cache.
A fresh source build, verify, coverage-java, mutation-java and status passed.
The build provenance and both tracked measurement reports matched byte for
byte. Git reported no changes in the clone. Scratch guards also rejected
missing and duplicate test IDs, a stale pin, an OPEN flag, missing gate
criteria, cleared discrepancy IDs, reordered traces and NaN. These checks
do not qualify a future positive gate evaluator.

Keep the original user brief outside the index. Its identical contents are
tracked in docs/project-brief.md. OCL-RS commits remain local. Only the two reviewed
OpenChemLib branches were pushed to ManuelSe/openchemlib. Both PRs target
Actelion/openchemlib master at submission. The validation pin remains unchanged.
