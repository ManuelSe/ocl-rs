# Self-organizing map training and scoring

[SomTrainingTest](../validation/java/src/test/java/SomTrainingTest.java)
covers nine cases against the [pinned calculation classes](https://github.com/Actelion/openchemlib/tree/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/calc).
Only the in-tree map implementations and controller interface were found
using these classes. No downstream application behaviour is inferred.

## Independent checks

- A hand-written 2 × 2 map contains rows (0, 4) and (9, 13). Across edges,
  the square roots of the absolute differences are 2 and 3. Their sum is
  the chaos score. A fixed draw of 2 gives a match score of √2. The query
  21 becomes 9 after subtracting 3 and dividing by 2, an exact match at
  (0, 1). Input 1 is displaced from the origin by 0.5/√3 and 0.5/√8.
  Two-coordinate RMS distance is tested separately with offsets 3 and 4.
- The text controls use tab-separated numbers, invalid numerals, misplaced
  reference coordinates and legacy variance 4. The latter must be written
  back as standard deviation 2. The binary map compares two 512-bit masks
  with two shared bits and four in their union. Repeating a single nonempty
  mask forces every key frequency to zero or one, independent of random
  draws. Its first and last bits and its final low pair survive a file round trip.
- Controller rows are copied as required by `SOMController`. A two-row
  dataset (1, 5) has population mean 3 and standard deviation 2. A fixed
  initial value of 2 removes random initialization from vector training.
  Quick search on the trained 2 × 2 grid and full search must yield equal
  distances. No tie-breaking order is assumed.
- With unit input and zero initial values, every cell of a full 5 × 5
  neighbourhood should receive half the kernel value at time zero. For
  squared distance fraction q, the linear, Mexican hat and Gaussian
  values are 1 − √q, 1 − q and 0.001 raised to q. Both clipped and
  wrapped distances are checked cell by cell. This detects duplicate
  updates when wrapping, including after the proposed change.

## Three pending upstream findings

| ID | Pinned behaviour | Independent expectation |
| --- | --- | --- |
| som-001 | A growing 16 × 16 grid starts at 2 × 2 with worker ranges for the final grid. A worker throws and the coordinator waits. | Worker ranges must fit the current 2, 4, 8 and 16 square grids. The serial control completes. |
| som-002 | At a radius between 1 and 2 the positive axial neighbour is skipped. Below 1 even the winner receives no update. | The radial weight is identical on both sides. At time 0.99 the winner still has weight 0.005. |
| som-003 | After 128 steps on three rows the cursor is 2. The first optimization step after changing to two rows throws. | A fresh training run should begin at row 0 of the current controller. |

The influence matrix includes offsets through the integer radius.
Its kernels depend on distance, with no directional term. The exclusive
bounds in the update loops exclude one side and turn a radius of zero
into an empty rectangle. The constant-stream control bypasses normalization
using the documented generated-input count of −1. The nearest node starts
at 2 and moves toward 1. Its excess over 1 after 64 steps must be the product
of 1 − 0.5 × (1 − i/64) for i from 0 to 63. The pin gives 1.5 for the node.
The corrected value is about 1.00000000209. The absolute tolerance of 1e−14
allows rounding from repeated updates. This fix changes newly trained maps,
including binary training that uses the same traversal. Saved maps and
their scoring functions are unaffected.

## Isolation and evidence

The growth check uses a separate JVM limited to one or two processors,
a 128 MiB heap and a 20-second deadline. A worker exception causes a
distinct exit code. The test checks the exception type and worker stack.
Without the handler, a separate thread dump on the pin showed the caller
waiting at `CountDownLatch.await` in `findBestMatchLocationSMP` after
worker failure. The probe process was terminated. In-process tests stop
and await only their own executors in teardown. Reflection is confined
to `mExecutor` because the map exposes no shutdown method.

JUnit Console ran with assertions enabled. The pin was exercised with
one and four active processors. The correction checks used two, with
a further single-processor run of the combined patch. Each standalone
example was compiled for Java 8 and run on the unchanged builds,
isolated changes and grouped builds. Only its own correction changed
the outcome.

| Configuration | Characterization | Corrected expectations |
| --- | --- | --- |
| 8b796f0e | 9/9 twice | 6/9 |
| 4a80692d | 9/9 | 6/9 |
| Combined 96c88f91 | 9/9 | 6/9 |
| Each single correction on 4a80692d | — | 7/9 each |
| One grouped diff or all three on 4a80692d | — | 9/9 each |
| All three on 96c88f91 in either order | — | 9/9 each |

The three source changes applied in either order yielded the same file
as the grouped diff. These cases leave arbitrary worker failure recovery,
interruption, constant-column policy and statistical convergence open.
No independent review or acceptance of the corrections is implied.
