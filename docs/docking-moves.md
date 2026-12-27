# Docking move distributions

## Prespecified development screen

Use 65,536 seed blocks. For block i from zero, use the big-endian
integer from the first six SHA-256 bytes of ASCII `ocl-moves-v1/i`.
Reject zero, duplicates and overlap with the three conformer studies.
Treat the blocks as independent draws for the power calculation.
Within-block independence is unnecessary.

In a disposable JVM, assign each seed to LigandPose.SEED before
constructing a new pose, then call randomPerturbation once. Restore
the default on exit. Use explicit staggered ethane with heavy sites
at (0,±0.77,0) Å and a methane site at (5,0,0). No rotatable bond
is available. The proposal should be a translation, a rotation or
a no-op with probabilities 1/3 each. Normalize translations by
2 Å and exponential rotation vectors by 2/0.77 radians. Both should
lie within the unit ball. The 0.0001 radian rotation dead zone moves
probability (0.0001 × 0.77 / 2)³ / 3 to the no-op cell.

Check three branch probabilities and, for each moving branch, eight
octants and four shells of equal volume. These 24 cells use the full
block denominator. Account for the dead zone in each octant and the
innermost shell. Reject movement in both blocks at once, out-of-range
vectors and nonfinite data. Use Rodrigues rotation and translation
on the initial sites to check pose positions within 10⁻⁹ Å. Sum the
two independent carbon-pair PLP values and compare with the PLP
contribution within 10⁻⁹ score units. These allowances exceed expected
floating point error for a handful of operations at these coordinates.

Separately use the same seed in a fresh Random with MCHelper on a
pentane graph. Start both rotor coordinates at zero. Check the eight
cells formed by the two bond choices and four equal signed angular
intervals from −π to π. One selected angle must be changed. Use a
fresh stream for the MCHelper acceptance probability at a score loss
of 0.0043, one temperature unit. This last check applies to the
higher-is-better similarity rule, distinct from the engine's energy rule.

For these 36 proportions use simultaneous two-sided Hoeffding bounds
with family error 0.01. Require every absolute deviation plus
sqrt(log(72 / 0.01) / (2 × 65536)) strictly below 0.02. At the
specified probabilities a simultaneous power lower bound is one minus
72 exp(−2 × 65536 × (0.02 − radius)²). The two percentage point margin
is a development screen for a distorted proposal distribution. It has
no interpretation as affinity accuracy. Require an exact replay with
different process counts. Retain all cases including failures.

## Observation on 2026-12-27

Both independent runs gave identical raw streams. The first used two
workers and four chunks. The second used three workers and six chunks,
including a final single-seed chunk. All 36 checks passed. The largest
absolute difference was 0.002594, for the second rotor in the second
angular quarter. Adding the radius of 0.008232 gives 0.010826, below
0.02. The simultaneous power bound at zero difference was 0.99999906.
Maximum coordinate error was below 1.85 × 10⁻¹⁵ Å and the largest PLP
error was below 6.22 × 10⁻¹⁵. See the [observed counts](../reports/moves.json).

Fifteen malformed inputs were rejected. Shifting counts between
octants without changing shell or branch totals failed the two
affected comparisons. An acceptance count of 24,880 passed at the
upper boundary and one additional success failed. An explicit quarter
turn and seven points on the pair potential test the geometry and score
calculations independently.

After setup and build-java, use `python3 scripts/moves.py` to capture
again. Use `python3 scripts/test_movement_reports.py` to check both
committed summaries and synthetic controls without rerunning the
experiments. The first capture used the identical Java probe from a
scratch directory. Its source, build and JAR digests matched at start
and finish. The raw data remain local. These idealized contacts do not
establish full-search ranking, enrichment or protein binding accuracy.
