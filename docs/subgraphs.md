# Fragment membership and descriptor weights

[SubgraphTest](../validation/java/src/test/java/SubgraphTest.java)
exercises [SubGraphIndices](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/descriptor/flexophore/redgraph/SubGraphIndices.java),
MultCoordFragIndex and DescriptorWeightsHelper. Use
`python3 scripts/project.py test-java` for the pinned characterization.

## Linkers

A path from a selected atom ends on entering another selected group.
Count distinct groups reached. In a three-carbon chain with each carbon
selected separately, the middle carbon has two neighbours and each end
has one. A neutral carbon linker gets normal weight 1. An endpoint
gets mandatory weight 2. Charge and heteroatom checks are independent.
The charge predicate sums formal charges, including cancellation.

For every labelled simple graph on five carbon atoms, compute transitive
closure using only unselected atoms as intermediate vertices. Test all
31 nonempty subsets of singleton groups and each group as a starting
point. These are graph fixtures, including disconnected components.
No stability or synthetic feasibility is assumed.

For **subgraph-001**, all three unchanged builds miss 35,280 of 81,920
decisions with zero false positives. The first hit terminates the entire
search from a starting atom. Stopping only that path gives full agreement
alone and in the cumulative build. The other two proposals leave all
counts unchanged. Additional checks cover 72 chain placements including
opposite bond orderings, multi-atom groups and two paths to one group.
Arbitrary overlapping group assignments remain outside the graph sweep.

## Membership and hashing

- **subgraph-002** compares all 64 triples from 1 to 4 with {1,2,3}.
  The pin accepts 27 triples including repetitions. Only six are
  permutations. The same issue reaches MultCoordFragIndex. The fix
  compares sorted copies and leaves the caller's array untouched.
- **subgraph-003** addresses inherited identity hashing despite value
  equality. The characterization checks the declaring class to avoid
  reliance on a particular JVM identity collision. The candidate must
  retrieve reversed keys from a hash set. The standalone example missed
  the lookup on all three parents. Never mutate indices while keyed.

All 256 pairs of subsets of four indices are checked against bit masks.
The threshold merge returns a new list but reuses and expands the first
participating object. The in-place merge shrinks its list. Both effects
are retained.

Both expectation sets ran on 8b796f0e, fca222ea, 4a80692d, the three
isolated candidates and the cumulative build. All 14 runs of seven tests
had exactly the expected outcomes. All three examples were compiled
for Java 8 and run on the parents, isolated and cumulative candidates.
