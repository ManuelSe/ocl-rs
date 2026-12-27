# Harmonic bond and dihedral restraints

The [potential energy package](../upstream/openchemlib/src/main/java/com/actelion/research/chem/potentialenergy)
defines both terms with force constant 50. The tests use Å and kcal/mol.
Bond displacements are in Å. Torsion inputs use degrees, with the width
applied on **each** side of the target. Angular displacements in the
quadratic energy use radians. Both terms read the current conformer and
accumulate into a caller-supplied array in xyz order.

## Analytical controls

[HarmonicBondTest](../validation/java/src/test/java/HarmonicBondTest.java)
uses the C–O bond of ethanol with a 1.5 Å target and a 3–4–5 direction
triangle. Extension and compression by 0.25 Å cost 1.5625 kcal/mol each,
with opposite slopes of magnitude 12.5. Both bond orders preserve the
untouched carbon and the gradient already in the buffer. A central
difference with a 10⁻⁵ Å step checks the x projection to 2 × 10⁻⁹.
Direct arithmetic permits 5 × 10⁻¹⁴ for coordinate rounding. Coincident
sites give the pinned zero gradient at a cusp where moving apart reduces
the energy.

[TorsionIntervalTest](../validation/java/src/test/java/TorsionIntervalTest.java)
places the central bond along x. Terminal projections onto yz are
(1, 0) and (cos φ, −sin φ), giving the signed angle φ under the
[Coordinates convention](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Coordinates.java).
For angles in degrees, let d be the absolute difference from the center.
The independent deviation is max(0, min(d, 360 − d) − width).

**force-013** concerns the angular interval. A torsion at 0° is allowed
by 350° ± 20°. The pinned energy of 829.3209253693141 is the penalty
for 330°. Outside the interval at 30°, the deviation should be 20°.
The pin charges 300°. The candidate reduces the signed difference to
a half turn on either side before applying the allowed width. At an
antipodal tie there is no unique downhill direction. Only the energy
is asserted there.

[TorsionDerivativeTest](../validation/java/src/test/java/TorsionDerivativeTest.java)
uses seven angles, including 180° and both sides at 0.0001° separation.
The 140° ± 10° interval avoids wrap ambiguities at all these points.
Each case is repeated with the chain reversed and with rigid rotation
and translation. Two central differences per coordinate use steps 10⁻⁵
and 5 × 10⁻⁶ Å. The tolerance of 3 × 10⁻⁸ covers truncation and subtraction
of rounded energies near 100 kcal/mol. The first terminal atom moves
on a circle of radius 1.2 Å. Its z derivative magnitude equals the
absolute angular slope divided by 1.2. Translation requires zero net
gradient.

**force-014** concerns the derivative. The caller passes a null rear
atom array to
[StatisticalTorsionTerm](../upstream/openchemlib/src/main/java/com/actelion/research/chem/conf/torsionstrain/StatisticalTorsionTerm.java).
The helper then skips both terminal atoms. At 270° a central derivative
also has the wrong sign. The candidate differentiates the signed torsion
in the shared helper. The existing threshold on plane normals is preserved.
Statistical torsions also call this helper. For their two reversed bond
vectors V = 2C − A − B the derivative propagates with coefficient 2
to C and −1 to A and B. A quarter-turn example checks both virtual
terminals directly, including the missing center contributions.
The separate conversion from bond vectors to absolute virtual positions
and the statistical spline units are outside this correction.

## Evidence

Run `python3 scripts/project.py test-java` after integration. Focused
`javac -proc:none` and `java -ea -jar <junit-console> execute` runs
passed six tests twice on pin `8b796f0e`, on release 2026.12.2 and on
`4a80692d`. The two corrected assertions failed against each parent.
Matching expectations passed for both isolated Java 8 fixes and their
combination. Each example was run against each parent and isolated fix.
A scratch mutation reversing the bond gradient failed the slope check.

A separate sweep used centers 0 through 360 by 10°, torsions 0 through
355 by 5° and widths 1, 10, 25, 90, 179, 180 and 220°. Energy tolerance
2 × 10⁻¹² covers degree conversion and squared displacements. A second
sweep used 256 four-point geometries with xyz coordinates twice successive
Java Gaussian draws from seed 74 and a 180° ± 5° window. Central differences
at 10⁻⁵ Å used tolerance 10⁻⁶ times the larger of one and the derivative
magnitude to accommodate short projected arms. Each build gave the same
failure counts.

| Variant | Energy failures / 18,648 | Gradient failures / 3,072 |
| --- | ---: | ---: |
| Unchanged | 5,485 | 2,232 |
| Interval only | 0 | 2,232 |
| Derivative only | 5,485 | 0 |
| Both | 0 | 0 |

These observations await independent review.
