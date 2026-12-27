# Flexible alignment geometry

`FlexibleGeometryTest` isolates the projection of Cartesian derivatives into
the pose variables in `phesaflex/EvaluableFlexibleOverlap.java`. It also checks
the separate branch for reference volumes. These are three local proposals
awaiting review. They reproduce on `8b796f0e`, 2026.12.2 and `4a80692d`.
The merged [alignmentshape-001 through 004](shape-alignment-audit.md) and
[005 and 006](flexible-search-audit.md) concern other calculations.

## Independent geometry and tolerances

Oxalyl chloride has six atoms and one rotatable central bond. We use explicit
Cartesian coordinates, zero pharmacophore weight and a high strain reference
to study shape alone. The independent calculation integrates pairs of spherical
Gaussians using the radii in `VDWRadii` (1.77, 1.50 and 1.82 Å for C, O and
Cl), the `MolecularVolume` exponent coefficient 2.41798793102, amplitude
2√2 and the 3.2 Å cutoff. With widths a and b at distance d, the product
integral is 8 × (π / (a+b))^(3/2) × exp(−ab d² / (a+b)). The independent
objective is −AB / (AA + BB − AB).

This calculation uses Math.exp. The production lookup interpolates a 0.01
grid, with relative interpolation error bounded by exp(0.01) × 0.01² / 8
on a cell. At these geometries we check shape values to 3e−5 and derivatives
to 1e−5 against the direct Gaussian calculation. Central differences at
1e−5 and 5e−6 radians of the independent torsion objective must agree within
1e−8. For a second check the production scalar is differenced at 0.01 to
span interpolation cells, with absolute tolerance 1e−4. Common translation
invariants use 1e−12. These checks avoid cutoff crossings and do not certify
the pharmacophore derivative, MMFF energy or behavior at cutoff boundaries.

## alignmentshape-007 · Torsion axis

At 1.2 radians and a 1.5 Å central bond, the reported derivative is 0.054608.
Direct integration gives 0.036405. The cross product in `getFGValue` uses the
full bond vector. Its magnitude multiplies the angular derivative by 1.5.
The same factor follows a 1.6 Å bond and disappears on a unit axis. The
proposal normalizes each nonzero axis before taking the cross product.

## alignmentshape-008 · Rotation center

`updateLigandCoordinates` rotates about the original fit center. Applying
the derivative matrix to uncentered positions adds the torque from an
unintended origin shift. For a +4 Å common x translation the objective
stays at −0.709726 and the y rotation derivative changes from −0.160976
to −1.804514. At zero rotation the error equals −4 times the z translation
derivative. Both signs of the shift and all six centered rigid derivatives
are checked. Subtracting the center from cached coordinates before applying
the rotation derivatives restores the invariant in all 25 further nonzero
rotations. Their maximum discrepancy drops from 2.10822 to 2.78e−16.

## alignmentshape-009 · Reference volume positions

`getFGValueShape` uses the fit conformer for atomic overlap but reads the
internal pose vector as xyz triples in the reference volume loop. Six atoms
need 18 Cartesian entries. Reading index 7 of seven pose variables throws.
Using the actual conformer gives 213.3053 in the standalone inclusion example.
The corrected test checks the incremental overlap and Cartesian derivatives
for both signs, then removes the volume to recover the atomic baseline.

For Cl₂ with atoms 1 Å either side of an inclusion center the two arrays
both have six entries. The zero pose vector puts both atoms at the center,
silently contributing 50.5048. The direct product integral gives 35.060615
and production interpolation with the corrected coordinates gives 35.061053.
The proposal changes the reference volume branch only. Fit-side volume
handling in self overlap is outside this check.

## Verification

Compiled tests with `javac -proc:none` against the pin and JUnit. Applied
each proposed patch to the corresponding parent sources in isolation and
together, compiled with `javac --release 8`, then ran
`java -ea -jar junit.jar execute --class-path <classes:jar> --select-class FlexibleGeometryTest`.
The pin was run twice, the release and snapshot once each. All six original
observations passed without skips. The separate corrected expectations
(`PIN=false`) produced exactly three failures per unchanged parent, two
per isolated overlay (the two unrelated issues), and zero for the combined
overlay. The three Java examples were run on every parent, corresponding
isolated overlay and combined overlay. Their rounded results are above.

### Search trajectory checks

Corrected gradients can change the optimizer trajectory. The previous
corrected `FlexibleSearchAuditTest` on the comparison snapshot passes 4/4
on the unchanged parent, 009 alone and all three together. Both 007 and
008 alone pass 3/4. The failure in `initialScoreDiscrepancy` concerns
prior trajectory assumptions. With 007 the initial x translation for the
five-carbon alcohol is zero to six decimals and fails the negative sign
check. With 008 the three-carbon first score drops from 0.999859 to
0.962626, less than the original 0.04 separation. The two final paths in
that case differ by 0.072912 Å at most. Earlier tests and their accepted
expectations remain unchanged.

A supplemental local replay independently checked the actual first decision
and the final coordinates for both chain lengths on all five snapshot
variants. To reproduce it, use the explicit alcohol fixtures, independent
Gaussian scoring, seed 12345, 50 proposals and LBFGS settings of
`FlexibleSearchAuditTest`. Track the initial translation and initial score
separately. At the first proposal check that the proposed score lies above
the translation and below the initial score. Replay twice, starting with
the score and with the translation. At the first decision the former rejects
and the latter accepts. Compare the delivered pose to each replay at 1e−9 Å.
All ten poses matched the score-based path and rejected the translation
path. Maximum absolute coordinate differences from the translation path
are listed below in Å.

| Snapshot overlay | Three carbons | Five carbons |
| --- | ---: | ---: |
| Parent | 1.785460 | 1.193743 |
| 007 | 1.219025 | 0.956746 |
| 008 | 0.072912 | 1.399611 |
| 009 | 1.785460 | 1.193743 |
| All three | 1.162960 | 1.436565 |
