# Paired first-return conformer screen

## Prespecified development protocol

Use the project pin, synthetic structures and 8,192 seed blocks. Within
each block run four fresh generators with the same seed. Inputs and
zero-based heavy atom order for analysis are fixed below.

| Compound | First traversal | Second traversal |
|---|---|---|
| Butane | CCCC (0,1,2,3) | C(C)CC (1,0,2,3) |
| 1-chloropropane | CCCCl (0,1,2,3) | ClCCC (3,2,1,0) |

Use the first six bytes of SHA-256 of ASCII `ocl-powered-v1/i`, interpreted
as a big-endian integer, for i = 0 through 8191 in order. Require distinct,
nonzero 48-bit seeds because java.util.Random uses only 48 bits. Seeds
are shared across conditions, never counted as independent within a block.
Use STRATEGY_PURE_RANDOM with 400 torsion sets, no fragment cache or
fragment minimization. Inspect only the first returned conformer before
relaxation. Keep all cases and fail on a missing return.

Classify the end groups about the central C–C axis by signed projected
angle. Reject eclipsed states with cos(3φ) ≥ 0. Count anti, positive
gauche and negative gauche. For each basin test both butane traversals
against 1/3, and for both compounds compare the probabilities across
traversals. These twelve comparisons are one family. Equal selection
and equal survival of three torsional states motivate the butane target.
No uniformity assumption is made about chloropropane. The primary question
is whether atom order materially shifts the first-return distribution.

Require simultaneous 99% two-sided Hoeffding intervals strictly inside
±0.05 for butane deviations from uniformity and ±0.09 for traversal
differences. These development margins flag a change of one draw in
twenty and about one draw in eleven, respectively. They tighten the
previous ±0.125 butane screen and do not define a release criterion.

With n independent seed blocks and 12 comparisons, the radius is
w √(log(24/0.01)/(2n)). The indicator range width w is one for a single
frequency and two for a paired difference. At ideal targets the chance
of missing equivalence on any metric is bounded by the sum over metrics
of 2 exp(−2n((margin−radius)/w)²). Require the resulting conservative
joint power bound to exceed 0.99 before collection. This models independent
pseudorandom seed blocks and places no independence assumption on the
four poses within a block. Beyond the margins, false acceptance of
equivalence requires simultaneous coverage to fail.

## Reproduction

After `python3 scripts/project.py setup`, run `python3 scripts/powered.py`
from the project root on Linux. The runner checks the JAR against the
local build record and pin. The two passes start independent JVMs per
512 blocks (16 shards per pass, at most four at a time, 256 MiB Java
heap and 600 s timeout each). Keep the machine free for other builds
by running at low CPU priority with `nice -n 10` if needed. This is a
separate workload outside the fast test suite.

[Java collection](../validation/ensembles/PoweredProbe.java) emits
one space-separated line per pose. Columns are seed, input SMILES,
four sets of atomic number and x,y,z in Å in heavy atom input order,
then the six pair bond orders in increasing (i,j) order for i < j,
with 0 for absence. The [Python comparator](../scripts/powered.py)
requires byte-identical replays and verifies every key and graph.
Local files are `reports/local/powered-1.txt`, `powered-2.txt` and
`powered.json`. SHA-256 values in the report bind the raw capture,
build record, code and JAR. No reference data are promoted.

For each ordered path A–B–C–D project B→A and C→D onto the plane
perpendicular to B→C. Their dot product divided by the product of
their lengths gives cos(φ). Use the triple-angle identity to exclude
angles at least 30 degrees from the closest staggered state. For a
positive cosine, use the sign of the B→C unit vector dotted with
the cross product of the two projections. Reversing all four indices
preserves this label. This is a geometric labeling convention independent
of the Java dihedral sign. Require a projected length product above
0.25 Å² to reject nearly collinear geometry. The central bond must
be between 1.1 and 1.8 Å. All bonds must be between 1.1 and 2.05 Å
to allow C–Cl. Other heavy atom pairs must exceed 1.9 Å. These broad
collapse checks do not establish low strain or realistic energy.

Controls include three ideal torsions in either direction, a balanced
population and thirteen required rejections. Corrupt a seed, traversal,
element, coordinate, bond, stream length in either direction, or block
count. Reject collinear and eclipsed geometry. Change 500 of 8,192
balanced blocks to impose a frequency or traversal effect whose point
estimate remains inside its margin while its interval crosses it.
Also collapse the second chloropropane traversal to one basin.

The confidence radii are 0.02180 and 0.04359. At ideal probabilities
the joint acceptance probability is bounded below by 0.99820. Results
apply only to these traversals and settings. They cannot establish
equilibrium occupancies, equivalence of energies, matching structures
within each basin, independent scientific sign-off or general validity
of the pseudorandom model.

## First pass and follow-up diagnostic on 2026-12-20

The first capture on 8b796f0e contains 32,768 poses (SHA-256
`1d687818a4aa7a9107ebf4344afe03aa7c557a79d02a9d562ee030c3fa11a59c`).
All twelve intervals fit inside their margins. The largest absolute
butane deviation was 0.001384 or less. Both traversal contrasts were
zero in all three basins. All four inputs gave 2,742 anti, 2,728
positive gauche and 2,722 negative gauche labels. All 13 required
rejections succeeded. No pose was dropped. Short interrupted timing
runs were discarded before the four-worker collection. The decision
criteria and seeds were fixed before those timing runs.

A separate exploratory check explains the identical labels within
every seed block. The [random sampler](../upstream/openchemlib/src/main/java/org/openmolecules/chem/conf/gen/TorsionSetStrategyRandom.java)
draws fragment indices before torsion indices. On each seed construct
a fresh `java.util.Random(seed)`, consume two `nextInt(1)` calls for
the two rigid fragments and compare the following `nextInt(3)` with
the geometric label. The index-to-label association was estimated
after collection. Columns below are anti, positive, negative.

| Index | Third draw | Fourth draw as a control |
|---|---|---|
| 0 | 0, 0, 2722 | 916, 903, 878 |
| 1 | 2742, 0, 0 | 919, 921, 880 |
| 2 | 0, 2728, 0 | 907, 904, 964 |

The one-to-one correspondence disappears with one extra draw.
Pairing controls random choices tightly here. It does not establish
independence between traversals or quadruple the effective sample size.

## Replay

The second four-worker pass reproduced the entire first capture byte
for byte. The [development report](../reports/powered.json) records
each effect, the simultaneous intervals, control count and file digests.
These two passes used the same 8,192 seed blocks, so only one pass
contributes to the interval calculation.

## Independent angle check

Order the four positions as above. For consecutive bond vectors a, b, c
use the plane normals a×b and b×c. Evaluate the signed angle with
atan2(|b| a·(b×c), (a×b)·(b×c)). This second calculation on both captures
puts all torsions within 8° of a staggered position for butane and 5°
for chloropropane, to the nearest degree. Each signed basin count
matches the projected-angle calculation. Pairing the second butane
traversal with the previous block, wrapping at the first, gives 5,477
discordances instead of zero. Mean terminal bond lengths were 1.553 Å
for butane and 1.771 Å for chloropropane. Shared labels alone say
little about agreement of the Cartesian coordinates.
