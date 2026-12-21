# Fixed pose ranking and gradients

[DockRankingAuditTest](../validation/java/src/test/java/DockRankingAuditTest.java)
uses two synthetic, neutral methane molecules. Each has four explicit H atoms
in tetrahedral directions with components ±0.625 Å. The carbon centers start
at (0, y, 0) and (5, y, 0). A 0.5 Å grid with 10 Å padding around the
initial ligand lets the ligand move inside and outside the scoring region.
The binding site includes all five receptor atoms for ChemPLP and just the
carbon for IdoScore, following
[DockingEngine](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/docking/DockingEngine.java).
Each engine is initialized through LigandPose and used serially.
No sampling, alignment or minimization is involved.

## Ranking oracle

The only active intermolecular ChemPLP term is the nonpolar carbon pair.
For rigid translations the MMFF94S+ internal energy is constant. Subtracting
the separated in-grid score cancels it. The [piecewise model](docking.md)
then gives the following ascending order in native score units.

| C–C separation (Å) | Pair | Grid penalty | Relative score |
| ---: | ---: | ---: | ---: |
| 4 | −0.4 | 0 | −0.4 |
| 5 | −0.2 | 0 | −0.2 |
| 3.5 | −0.2 | 0 | −0.2 |
| 7 | 0 | 0 | 0 |
| 1.7 | 10 | 0 | 10 |
| 16 | 0 | 500 | 500 |

The plateau has depth 0.4. Both ramp midpoints give half that depth,
and the midpoint of the clash region gives half the height of 20.
DockingResult compares the tied scores equally. A stable sort preserves
their insertion order. The score, component map and molecular identity
must survive encoding and decoding. Bump penalties are separate from the
component map. The IdoScore control checks clash, attraction, separation,
bump, return to the starting pose and the current null contribution map.

The strain test changes the reference energy from 0 to −20 while holding
the same ligand at 5 Å. Let δ be its internal energy at reference zero,
inferred from the low-strain score for this metamorphic comparison only.
The new strain difference is δ + 20. Above the cutoff of 10, the component
map and getScoreOrig use the excess δ + 10. The optimization objective
adds δ + 20. The final getScore subtracts δ + 20 from getScoreOrig, giving
−10.2 independently of δ. This convention is explicit in ChemPLP.

## Discrepancies pending review

- **docking-001** · idoStateDiscrepancy. After a 1 Å translation,
  IdoScore.updateState passes the six pose parameters to an MMFF state
  with 15 Cartesian entries. The length assertion fails with assertions
  enabled. Otherwise six entries are written before the bounds exception.
  The pose itself is unchanged. ChemPLP.updateState and both getFGValue
  paths pass Cartesian coordinates. No call to the failing public method
  was found in DockingEngine. The proposed change uses getCartState and
  the candidate test inspects the MMFF coordinates before reevaluation.
- **docking-002** · rotationPivotDiscrepancy. The carbon is the arithmetic
  center of the five ligand coordinates. Rotation about that center cannot
  move it. At y = 2 the z derivative instead equals −2 times the x
  derivative, giving +0.8 for ChemPLP. Both engines show this origin
  dependence. LigandPose uses absolute positions in the derivative while
  updateLigandCoordinates rotates about origCOM. Subtracting origCOM from
  a copy of each cached position restores agreement. A linear potential
  equal to the first hydrogen's x coordinate tests genuine nonzero torque
  at two orientations. The control uses y = 0 and the candidate also uses
  y = 2. DockingEngine.mcSearch evaluates this gradient during optimization.
- **docking-003** · positionGradientDiscrepancy. DockingEngine uses
  potentialenergy.PositionConstraint for MCS docking and LigandPose adds
  it for native refinement. These are distinct from the
  [MMFF classes](model-audit.md). Beyond a tolerance of 0.5 Å, a displacement
  of 1 Å costs k × 0.5² / 2. At k = 50 the derivative along the displacement
  is 25. ChemPLP returns 0.5. Separate tests displace atom 0 or 1 by
  (0, −0.6, 0.8) with k = 1 or 50. The expected increment (0, −0.3k, 0.4k)
  starts at 3 × atom. The observed increment omits k and starts at atom.
  The proposed fix changes only the three gradient contributions.

## Reproduction and limits

Run `python3 scripts/project.py test-java` after integration. The focused
JUnit command is `execute --class-path <tests>:<jar> -c DockRankingAuditTest`.
All nine tests passed twice on the pin. The observations and proposed
corrections were checked with assertions on and off on 8b796f0e, 24c640de
and 8172df5a. Three corrected tests failed against the unmodified pin.
Each isolated patch passed its corresponding test and control. All nine
passed together with the three changes. Mutating the 4 Å expectation from
−0.4 to −0.2 failed fixedScoresAndRanking.

Short sums use 1e−12 absolute tolerance to cover rounding in score
subtraction. Central differences use 1e−5 and, for the central contact,
1e−6 in Å or radians. The 1e−8 derivative tolerance covers cancellation
at these steps and second-order truncation away from profile corners.
The panel covers finite scores and rigid ligands. It does not measure
changes to optimized poses, torsional derivatives, experimental affinity
ranking, enrichment, or docking success on held-out complexes.
