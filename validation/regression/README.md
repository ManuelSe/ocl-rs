Preserve malformed C1CC followed by benzene in the transport test. Keep the
permissive C( observation separate. Neither case establishes an upstream bug.
Reserve historical builds for issue 183 and PR 184 in the next milestone.

## Two open cache findings

Run the separate reproducer from the root after setup.

```sh
java -ea -cp .cache/source/target/openchemlib-2026.12.1.jar validation/regression/HistoryProbe.java
```

The probe builds graphs directly without SMILES. It distinguishes constructing
the desired graph before priming caches from editing it afterward. See
[graph findings](../../docs/graph.md) and [open records](../deviations/open.json).
Run verify to execute both the paired JUnit cases and the separate reproducer.
A change to either pinned outcome must trigger review, even a correction.
