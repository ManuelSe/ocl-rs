# Closest pairs after edits

The package-private `smile.clustering.FastPair` constructor consumes a
permutation of contiguous point IDs. It can reorder that array. Use
a fresh copy per test. A reported minimum must be the distance
between two distinct active points at the global minimum. The endpoints
must be in increasing order. Any minimizing pair is allowed.

## Two operations

With distances 8, 5 and 5 for edges 01, 02 and 12, lower 01 to 3
and call `updateDistance(0, 1)`. The minimum becomes zero, the ID of
one endpoint. Each shortened cache entry gets the other point's ID.
This also occurs when an edge increases but falls below a stored
sentinel. Start in order 210, lower 01 to 3 via `updatePoint(1)`
and increase it to 7 via `updateDistance(1, 0)`. Pair 01 is returned
at 1. Either edge to point 2 would be correct at 5.

In a separate two-point set remove 0 and add it back at distance 3
from 1. The pair returned is 11 at the largest finite float. The
search runs before insertion and assumes only one point exists.
With insertion first, the search sees both points. With the measured
distance stored at both endpoints, a shortened edge has its actual
weight. These are the two changes in the local proposal smilepair-001.

The [regression](../validation/java/src/test/java/PairUpdateTest.java)
uses reflection for access and calls only public operations on the
package-private class. The control changes the whole point for both
steps. The main HierarchicalClustering loop uses remove and updatePoint.
No caller of add or updateDistance was found in that loop. The [centroid
merge checks](distance-matrices.md) address a separate public contract.

## Independent scan

The [sweep](../validation/differential/PairSweep.java) assigns 0.5,
1.25 or 7.5 independently to the six unordered pairs. These are
finite dissimilarities, without a triangle inequality assumption.
Use all 729 tables in all 24 input orders. For each ordered pair try
all three replacement values, separately with a single edge update
and a whole point refresh. Start each trial from fresh caches. Also
remove suffixes of lengths one through four and insert them again.
Skip requests for a pair below two active points. Scan the active
submatrix directly after each eligible step.

| Operation | Comparisons | Wrong distance | Invalid or nonminimal pair |
|---|---:|---:|---:|
| Initial | 17,496 | 0 | 0 |
| Update one edge | 629,856 | 145,192 | 64,828 |
| Update a point | 629,856 | 0 | 0 |
| Remove | 122,472 | 0 | 0 |
| Insert second point | 34,992 | 17,496 | 17,496 |
| Later insertions | 122,472 | 4,032 | 4,032 |

Counts in the last two columns can overlap. Later insertions include
effects carried over from earlier steps. These are repeated trials of
two faults. No inference about the frequency in applications follows.

The table repeated with assertions enabled and disabled on the pin,
two release builds, master 46b34fc3 and combined tree bfcbb790.
Correcting just the distance assignments cleared only the edge row.
Reordering just insertion cleared only the insertion rows. The complete
isolated fix 80d4de318 and combined tree ee6733c6 passed every
comparison. The seven full builds also replayed the Java 8 example
and both JUnit orientations. The proposed expectation failed at
updates line 58 on the five unchanged builds. The control always passed.

Compile and run with the chosen jar in OCL and an empty directory in OUT.

```sh
javac -proc:none --release 8 -cp "$OCL" -d "$OUT" validation/differential/PairSweep.java
java -ea -Xmx256m -cp "$OUT:$OCL" smile.clustering.PairSweep
java -da -Xmx256m -cp "$OUT:$OCL" smile.clustering.PairSweep
```

No NaNs, infinities, negative distances or repeated point IDs are
included. The table does not specify the policy for empty input arrays.
