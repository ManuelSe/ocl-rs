# Torsion paths with a single stored orientation

Development protocol before seed collection. Select from XC[C@H](Y)Z
using single atoms C, N, O, S, F, Cl, Br and I, with Y lexically
before Z. Keep structures with a signed central torsion key where
the positive entry is present and the negative absent. These are
OC[C@H](C)F, IC[C@H](C)O and SC[C@H](C)O. An exploratory structural
lookup used seed 1. No modified resource path is used in this study.

For XC[C@H](C)Z use the positive presentation followed by
Z[C@@H](C)CX, then both mirrors. Use X and Z respectively as O/F,
I/O and S/O. Map source coordinates into methyl, stereocenter, Z,
methylene and X order as 32410 or 21034. Require the entire heavy
graph, element identities and normalized oriented volume over 1e−8
after sign correction. The three directions methyl, Z, methylene
are an even permutation of the three heavy neighbors as encountered
in the first presentation.

Use the same [four-slot procedure](halogen-protocol.md), strategies,
400-set limit and first-return rule. Replace the seed label with
ocl-inverse-paths-v1. Use 12,288 blocks, disjoint from the earlier
schedules and the exploratory seed. Require identical output across
two worker counts. Count the first null and all later slots as
exhaustion.

Measure Z–center–methylene–X with plane normals. Negate the signed
mathematical dihedral for the positive presentation to match the
COD orientation, then additionally reflect the mirrors. Classify
by nearest circular distance to the following fixed centers in degrees
in ascending order. Use the lower indexed center for ties within
1e−8 degrees and report tie counts. Retain raw rounded-angle counts
and maximum residual from the nearest center. These bins define
outcomes, without assuming that empirical weights predict return order.

| X/Z | COD line, one-based | Centers |
| --- | ---: | --- |
| O/F | 4759 | 289 |
| I/O | 4837 | 186, 293 |
| S/O | 4819 | 62, 182, 282, 300 |

For S/O, 281 and 283 represent a single peak for this calculation.
Their weights are 10 and 7. The nearest integer to their weighted
mean is 282. The difference from 300 exceeds the 15° merge span.

Compare traversals at fixed hand and mirrors at fixed traversal
within each of the six molecule and strategy groups. For each
of 24 pairs include all 625 sequences of four slots over four
possible peak labels and exhaustion, even if some are structurally
impossible. Include all 20 slot probabilities. Across the family
of 15,480 differences, require every absolute difference plus
sqrt(2 ln(200 × 15480) / 12288) below 0.10. As in the earlier study,
require the paired Hoeffding bound on joint power at zero difference
above 0.99. This tests coarse equivalence in model output under
the independent seed assumption. It cannot establish real populations.
