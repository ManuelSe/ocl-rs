# Which cycles survive the collection threshold?

The [earlier traversal study](ring-walk.md) compared summary statistics.
This follow-up compares ordered atom and bond lists and enumerates
the distance-preserving cycles of every development graph independently.
An isometric cycle has no pair of vertices joined by a shorter path
through the rest of the graph than by the shorter arc of the cycle.

## Reproduction

Use a completed Java build with the development [CCD projection](ccd.md).
Start each capture in a new output directory. The readers check the frozen
input digest. The reserved partition remains untouched.

```sh
input=reports/local/ccd-merged208/reference.jsonl
python3 scripts/test_cycle_inventory.py
python3 scripts/test_opposite_paths.py
python3 scripts/ccd_ring_lists.py "$input" reports/local/ordered-rings
cmp reports/local/ordered-rings/summary.json reports/ordered-rings.json
python3 scripts/ring_retries.py "$input" reports/local/long-retries
```

The [driver](../scripts/ccd_ring_lists.py) reads the pinned RingCollection
source from Git and compares it with the checkout. The only change in the
temporary overlay skips immediate backtracking along the starting bond.
The [Java probe](../validation/differential/CcdRingLists.java) maps every
cycle atom and bond back to the original projection row. Reverse the
atom insertion order while keeping bond order fixed. Hydrogen vertices
are omitted. This is a topology experiment. It does not test isotope,
stereochemical or aromaticity assignments.

## Independent graph checks

The [first enumeration](../scripts/ring_walk.py) bounds the circumference
during path extension using graph distances. The [second](../scripts/opposite_paths.py)
removes leaves and joins disjoint shortest paths from the least vertex.
For an even cycle the paths meet at the opposite vertex. For an odd cycle
they end at opposite ends of one edge. Every isometric cycle supplies
such a pair because both paths realize their graph distances.
The second search has no length cutoff. Compare complete edge sets per
record, including checks for duplicate cycles and consistency of each
returned atom sequence with its bond indices.

On all 32,768 labelled simple six-vertex graphs the second enumeration
agreed with permutation enumeration and Floyd–Warshall distances. Six
simple cycles of lengths 99 through 151 check both sides of the Java
cutoff. A chorded quadrilateral with a hydrogen checks the atom and bond
mapping. Its perimeter may appear in the raw list but fails the shortest
path criterion. Seven damaged examples exercise omissions, reversal
duplicates, repeated atoms, wrong and missing bonds, and incorrect
shortcut classification.

## Observations

Both enumerations agreed on all 41,857 structures. The longest isometric
cycle has length 72. The [report](../reports/ordered-rings.json) counts
cycles within structures. Each cycle counts once irrespective of its
traversal. The ordered list digest includes every raw ring before filtering.

| Selection | Isometric cycles |
|---|---:|
| Independent graph enumeration | 126,941 |
| Original atom insertion order | 123,514 |
| Reversed atom insertion order | 123,637 |
| Present in both orders | 123,363 |
| Present in either order | 123,788 |
| Missing from both orders | 3,153 |

The pin comparison uses the 41,840 completed inputs from the
[original capture](../reports/ccd-rings-pin.json). Every ordered raw
list was byte-identical to the guard on these records. Only the guard
contributes to the full Java totals for the 17 earlier timeouts.
The independent enumeration includes all 17.

Both orders retained every isometric cycle on 41,771 graphs. The
remaining 86 reached the collection threshold of 1,024 raw rings.
The threshold changes the search within each closure bond. The final
count can exceed it. Both orders omitted isometric cycles on these 86,
and the retained sets differed on 76. Taking the union was sufficient
only for WSQ among these 86 records. This is a limitation of interpreting
a capped collection. No completeness guarantee is assumed.

## Longer retries

The [separate retry](../scripts/ring_retries.py) runs seven structures,
two atom orders and two builds in 28 separate JVMs with a 600-second
deadline per process. Ten of 14 pin runs completed. JGH and 60C exceeded
the deadline in each order. All 14 guard runs completed, including both
JGH orders. All ten comparable summaries matched. Keep the earlier
10-second and 90-second observations. The timing of a timeout depends
on load, and splitting atom orders changes the unit of work.

An exploratory search also checked whether the end of each partial
path could still reach the starting vertex using unvisited vertices
within the remaining length. It preserved all ordered lists and was
faster on JGH. The additional search raised neighbour reads on every
prism control tested, including 70,655 to 105,198 on the 16-sided prism.
This alternative stays outside the proposed correction and the report.

The [cycle space and minimum-size analysis](cycle-span.md) measures
the consequences of truncation separately for raw ring lists and
ordinary ring helper queries.
