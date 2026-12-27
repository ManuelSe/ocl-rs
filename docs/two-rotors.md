# Paired two-rotor return distributions

## Prespecified development screen

Use the unchanged pin and pure random torsion selection, no cache, no
fragment optimization and 400 torsion sets per fresh generator. Collect
the first three returns before energy relaxation. Keep all five heavy
atom coordinates, atomic numbers and ten bond orders. Require a complete
chain with single bonds and finite coordinates. Treat missing returns
or degenerate projections as failures. No replacement seeds.

Use pentane CCCCC and C(CCC)C in path order 01234 and 40123. Use
1-chlorobutane CCCCCl and ClCCCC in path order 01234 and 43210.
For each path classify both consecutive four-site projections. For each
dihedral take the nearest of anti and the two signed gauche states.
Use the projected cosine below −0.5 for anti and the sign of the triple
product for the remaining states. Check the boundaries and sign with
synthetic geometry. Count exact sector ties separately. The two
projections together give nine ordered states. Test the frequency of
each state at each return position across traversals, for 54 effects.
No assumption of uniform occupancy, independence between torsions
or independence between returns is needed.

Use 8,192 blocks, each with a common nonzero seed across all four
traversals. The seed is the big-endian first six bytes of the SHA-256
of ASCII `ocl-two-rotors-v1/i`, for i from 0 through 8191. Check
uniqueness and separation from both earlier powered studies.
As in the [single-rotor study](return-transitions.md), model seed
blocks as independent draws. For differences in [−1,1], use the
two-sided Hoeffding radius sqrt(2 log(2 × 54 / 0.01) / 8192).
Require every absolute effect plus that radius strictly below 0.10.
This coarse development margin screens for traversal distortions of
ten percentage points. It does not define a release tolerance.
The simultaneous power bound at zero effects is one minus
108 exp(−8192 (0.10 − radius)² / 2). Compare two independent JVM
captures with different worker counts byte for byte. Report failures
without changing the margin or dismissing any seed.

## Observation on 2026-12-27

Both captures produced 98,304 frames. The raw files matched byte for
byte. Within each paired traversal comparison there were no sector
disagreements and no ties. All nine cells were occupied at each slot.
Counts ranged from 877 to 952 of 8,192. The simultaneous radius was
0.04762, the maximum observed absolute difference was zero and the
power bound at zero difference was 0.99858. Every one of the 54 checks
passed the prespecified screen. See the [counts](../reports/two-rotors.json).

The comparator rejected 13 damaged examples and a joint frequency
shift that leaves each one-rotor marginal unchanged. For the fixed
sample size, a count difference of 429 passed and 430 failed. Geometry
controls cover reflection, axis reversal, rigid motion, zero projection
and the signed sector boundaries.

After setup and build-java, run `python3 scripts/two_rotors.py` for a
fresh capture and `python3 scripts/test_two_rotors.py` for synthetic
controls. The initial capture used the identical probe in a scratch
directory. Its source and the JAR were checked against the recorded
digests. Both raw streams remain local. Equal sectors do not imply
identical Cartesian coordinates between traversals, realistic relative
populations, or transfer to rings, flexible branches or later returns.
