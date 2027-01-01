# Vetoes on identical ions

## mapper-007

The [regression](../validation/java/src/test/java/IonVetoTest.java)
places two separate sodium ions on each side and prohibits only the
second ion from pairing with the second product. The first reactant
must take the second product so that the second reactant can take
the first. Both assignments are then allowed. The same reasoning
applies to two chloride ions.

With CIP helpers ready, the public graph mapper reports success
and a graph count of zero. It delegates the remaining atoms to
[ReactionCenterMapper](../upstream/openchemlib/src/main/java/com/actelion/research/chem/reaction/mapping/ReactionCenterMapper.java).
Its constructor pairs the first two available ions and leaves the
second pair unassigned. Scoring does not repair the labels. Both
arrays are [1, 0]. In the isolated change they are [1, 2] and [2, 1].
The zero score is unchanged because the example has no bonds.

The [graph mapper](../upstream/openchemlib/src/main/java/com/actelion/research/chem/reaction/mapping/SimilarityGraphBasedReactionMapper.java)
allows null rows and forbids a pair only if its matrix entry is true.
The reproduction uses the same shape as the shared product mask in
`ChemicalRule.createVetoMatrix`. It uses the direct matrix API.
No built-in rule is assumed to generate this reaction. The greedy
veto handling was introduced by upstream commit 785529bf0. The
documented stopping condition of `mapObviousAtoms` allows unmapped
atoms when vetoes make completion impossible. Here a full allowed
assignment exists. The previously reported permutation count issue
[mapper-003](reaction-mapping.md) is separate.

## Reassignment and controls

Keep the greedy choices whenever all possible pairs have been made.
For a shortfall with vetoes, search from unmatched reactants. A free
product ends a path. A used product leads to the reactant currently
paired with it. Reassign along the path, giving one new number to
the previously unmatched reactant. No labels change on a failed
search. Repeat until the smaller side is exhausted or the search
fails. Visible reachability does not establish a unique chemical
origin for interchangeable atoms.

A four-ion case requires all three earlier assignments to move.
A carbon-13 seed and the obvious lithium pair must keep their labels.
The test calls scoring twice. It also checks a null veto matrix,
a feasible single-row veto and two identical veto rows leaving
only one available partner. See the [permutation checks](center-assignments.md)
for the separate bonded-atom path.

## Independent maximum

[IonPaths](../validation/differential/IonPaths.java) enumerates every
veto matrix on one to four sodium ions per side. Rows and columns
are offset differently by the fixed carbon-13 and lithium pairs. The
[reader](../scripts/ion_paths.py) checks the labels, count and vetoes.
For every subset of reactants, count its members and the distinct
products they can reach. The largest excess of the former over the
latter, including the empty subset, is the unavoidable number of
unmatched reactants by Hall's marriage theorem. Subtract this excess
from the number of reactants to obtain the independent maximum.
A separate direct enumeration of injections through size three agreed
on all masks. Five corrupted records were rejected.

| Sodium counts | Matrices | Below maximum on parent | Full smaller side newly matched | Pairs restored |
| --- | ---: | ---: | ---: | ---: |
| Equal | 66,066 | 21,953 | 17,743 | 22,439 |
| Unequal | 8,888 | 1,328 | 1,240 | 1,328 |
| All | 74,954 | 23,281 | 18,983 | 23,767 |

The documented public assumption is stoichiometry. The unequal cases
are sensitivity checks. The [report](../reports/ion-paths.json) records
the separate counts. The isolated change reaches the independent
maximum in every case. All 51,673 already-maximal records are unchanged
byte for byte. The pin, parent, upstream master and prior combined build
agree. Both assertion modes produced identical data per build.

## Cost

There is no new search with no veto matrix or a complete greedy
mapping. For R reactants and P products within a class, each
additional breadth-first search scans at most R × P edges and uses
O(R + P) temporary storage. There is at most one successful search
per additional matched pair, plus a possible unsuccessful search.
Many simultaneous shortfalls can therefore cost cubic time for
equal-sized classes.

A local Java 21 stress check of the first repair 79af5f57d used 1,024 sodium ions per side and a
256 KiB thread stack. A long chain requiring one additional match
completed without recursion. In a heavier case the first 512 rows
were unrestricted and the remaining 512 could only use the first
512 products. The repair recovered all 512 missing pairs. Median
constructor time on that input was about 246 ms versus 6 ms on the
parent, across five timed runs after three warmups with two active
processors. These are illustrative timings from a shared host.
Large constrained salt mixtures remain a performance risk.

## Replay

Use a fresh local directory for observations. Run the first two
commands per jar with the tags pin (8b796f0e), current26 (4a80692d),
master (46b34fc3), union95 (e5554acad) and repair (the isolated change
on current26). Run the reader after all five builds.

```sh
javac -proc:none --release 8 -cp "$jar" -d "$out" validation/differential/IonPaths.java
for mode in ea da; do
  java -"$mode" -Xmx512m -XX:ActiveProcessorCount=2 -cp "$out:$jar" IonPaths >"$raw/$tag-$mode.tsv"
done
python3 scripts/ion_paths.py "$raw" >"$raw/summary.json"
cmp "$raw/summary.json" reports/ion-paths.json
```

The short public example was compiled for Java 8. On all four
unchanged builds only the corrected alternating-path test fails.
On the isolated repair the corrected tests pass and the original
observation fails at the same test. No baseline is replaced.

As a separate compatibility check the same source edit was applied to
scratch copies of ReactionCenterMapper from all four source trees.
The six corrected ion and centre tests passed with assertions enabled
and disabled on each overlay. All eight repaired captures matched
the isolated result byte for byte. The overlay on e5554acad included
the earlier change to the count of permuted atoms.

## Combined impact

The isolated patch 79af5f57d and the pooled mapper revision 3ee740687
gave the same assignment arrays as integration 1f61b7eda. Release
2026.12.2 matched the original observations. Both assertion modes
were checked for every build. On the full set of drafts, all 463
heads integrated without a text conflict in four merge orders.
The portable diagnostic retained the two existing line-search
differences in 3,382 comparisons.

[VetoDepth](../validation/differential/VetoDepth.java) checks sizes
2 to 2,048. Run with assertions on and off using a 512 KiB thread
stack after compiling against the same jar. Compare the printed
counts with the side length. The first two schedules allow one more
pair than the original greedy result. One requires an alternating
path through all earlier pairs. The other allows all but the last
reactant to use any product. The final two controls respectively
prohibit all pairs or permit the identity. The program also checks
the exact arrays and requires the same labels on unaffected pairs.

## Shared restrictions and revised draft

The first combined experiment above used the initial search. Revision
a1310f4d6 skips a repeated scan when the next queued reactant uses
the same veto array by reference. All permitted products for that row
have been visited. The visited set only grows until a path is found.
The scan can therefore be skipped without changing which predecessor
is recorded. An equal but separately allocated row is still scanned.

Pass `share` to IonPaths to intern equal rows per example. The original
and shared schedules matched byte for byte, including the choice of
labels, on the parent, first repair, revised repair, revised pool
b727b5369 and combined revision 63dddc1c3. Both assertion modes and
the 2,048-ion controls passed. The [warmed comparison](ion-benchmark.md)
shows the remaining cost when many pairs need reassignment.

The portable run at 63dddc1c3 first lost access to DockingEngineTest
during a concurrent clean build. A repeat after compilation finished
completed 3,386 comparisons with the two original trajectory differences.
The review draft also records a scoring example with chlorine.
