# Parallel common substructures and fragment counts

These are standalone differential checks. A single parallel MCS call can
wait through several ten-second polling intervals. The exhaustive fragment
processor preallocates ten million bit arrays **per worker**. Neither
runner belongs to the default JUnit scan or its in-process coverage count.
The [chemical space checks](chemical-space.md) already exercise the
constructor, setters and creation in an isolated working directory.

## mcsreuse-001 · sequential batches

[McsBatchTest](../validation/differential/McsBatchTest.java) checks the
unmodified public `ExhaustiveMCSGeneratorParallel.process` in private
temporary directories, each child limited to two processors, 160 MiB
heap and 90 seconds. Inputs are generated with parser seed 84. Results
are checked by walking every single-bond path, counting atoms, verifying
charge and atom types, then sorting the labels with multiplicity preserved.

- `commonChain` checks CCCCO and CCCCN. The two self comparisons return
  the two inputs. Oxygen and nitrogen cannot be matched, leaving exactly
  four consecutive carbons in common. Intersecting those four with
  either input cannot introduce another graph.
- `batchReuse` checks butane followed by an empty batch. An empty batch
  has zero pairs. The original returns butane again. The correction
  returns an empty list.
- The separate `again` probe follows the first pair with OOOO. Only
  the oxygen chain should remain. On the pin this run was terminated
  after 85 seconds with a drained queue and four results reported.
  On a fresh one-processor run a thread dump at that point showed the
  coordinator polling at process line 151 and no MCS worker thread.
  A separate two-processor reproduction reached the same state. After
  correction the one-processor run completed with just OOOO on all
  three builds.

The input molecule list is already cleared per call. No documented
one-shot restriction or internal caller was found. Two independent
pieces of state carry across calls. The result map retains previous
graphs. The input pipeline still signals that all data have arrived.
A worker can finish processing the last item, see a closed empty queue
and return without passing through the no-work branch that clears its
calculating flag. The coordinator then waits on a flag no live worker
can clear. The proposal resets the pipeline, result map and comparison
counter at entry. A successfully completed call already checks that all
its workers have exited. This evidence covers sequential use only.

## Fragment frequency oracle

[ParallelFragmentCounts](../validation/differential/ParallelFragmentCounts.java)
checks the `ExhaustiveFragmentGeneratorParallizer` pipeline with one worker,
at most two bonds, no wildcards and three inputs. Butane contributes
three C–C edges and two adjacent edge pairs. Propan-1-ol contributes two
C–C edges, one C–O edge, one C–C–C and one C–C–O. With cleavage disabled,
each selection from cyclopropane would break its ring, so none qualify.

| Path | Molecules / occurrences without cleavage | With cleavage |
| --- | --- | --- |
| CC | 2 / 5 | 3 / 8 |
| CO | 1 / 1 | 1 / 1 |
| CCC with fragment flag | 2 / 3 | 2 / 3 |
| CCC retaining all source atoms | absent | 1 / 3 |
| CCO | 1 / 1 | 1 / 1 |

An initial check keyed by connectivity alone encountered two CCC entries.
Each pair of cyclopropane edges retains all three atoms. In
`ExtendedMolecule.copyMoleculeByBonds`, losing atoms sets the fragment
flag. Losing only the third edge retains the original molecule flag.
The check therefore distinguishes both representations and verifies
their counts individually. The [query flag correction](bond-selections.md)
is separate. These inputs have no query flags. No multiworker frequency
guarantee is inferred.

## Reproduction and verification

Use a JDK 21 shell with JAR set to the OCL jar and JUNIT set to
JUnit Console standalone. For a correction run, compile the separate
`PIN = false` copy of McsBatchTest with the corresponding patched jar.
Keep `again` separate because the original can stall.

```sh
out=$(mktemp -d)
javac -proc:none -cp "$JUNIT:$JAR" -d "$out" \
  validation/differential/{McsBatchTest,ParallelFragmentCounts}.java
timeout 200 java -ea -Xmx128m -jar "$JUNIT" execute \
  -cp "$out:$JAR" -c McsBatchTest
for rings in false true
do
  timeout 40 java -ea -XX:+UseSerialGC -Xmx896m -XX:ActiveProcessorCount=2 \
    -cp "$out:$JAR" ParallelFragmentCounts "$rings"
done
timeout 85 java -ea -Xmx128m -XX:ActiveProcessorCount=1 \
  -cp "$out:$JUNIT:$JAR" 'McsBatchTest$Probe' again
```

On pin `8b796f0e`, comparison `4a80692d` and combined trial `0fa3d1d1`,
both JUnit methods passed when selected individually on the unchanged
and corrected builds. The correction expectation for the empty batch
failed on each unchanged build with CCCC still present. The Java 8
draft example printed 1 then 1 before correction and 1 then 0 afterwards.
Both fragment settings passed on each unchanged build.
