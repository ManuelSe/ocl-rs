# Docking pose derivatives and restraints

The Java reference observations below concern OpenChemLib at `8b796f0e`,
2026.12.2 and `4a80692d`. Both changes are local proposals awaiting review.
The observations remain selected by `PIN` in the repository. A separate
challenge selects the scientific expectations on each modified class path.

## docking-007 · Derivative with respect to a dihedral

`PoseDihedralTest` uses a linear score with a known Cartesian derivative.
The central bond of butane lies along x. A terminal carbon 1.2 Å off the axis
has height 1.2 sin φ, hence derivative 1.2 cos φ per radian. Changing the bond
length along x leaves that circle unchanged. The height, translation gradient
and two central differences (steps 1e−5 and 5e−6 radians) confirm the geometry.

`LigandPose.getFGValue` crosses the full axis with the displacement of each
rotated atom. At zero angle with a 1.5 Å bond the returned derivative is 1.8
where the derivative of the actual score is 1.2. Multiplication by the axis
length explains all twelve combinations of lengths 1, 1.2, 1.5 and 1.7 Å with
angles 0 and ±π/3. A second weighted score checks all three torsions of a
translated and rotated hexane chain at once. Both ends move. The proposal
normalizes the nonzero axis. Coordinate updates, state buffer reuse, reset
behavior and unit axes are controls. The test uses heavy atoms for a
kinematic probe, with no force field or binding affinity interpretation.

## docking-008 · Missing optimization restraints

`DockingEngine.refineNativePose` passes a displacement allowance through
`LigandPose.addPositionalConstraints`. Common-substructure pose setup also
adds individual restraints. `IdoScore.init` creates an unused singular
`constraint` list. The actual inherited list populated by
`AbstractScoringEngine.addConstraint` goes unevaluated. The proposal resets
the inherited list on each new pose and evaluates it in `getFGValue`,
following `ChemPLP`. Ranking via `getScore` remains unchanged.

`IdoRestraintTest` separates these terms using explicit tetrahedral methane,
an empty binding site, grid clearance and a high strain reference. One heavy
atom moved 1.5 Å with 0.5 Å allowed incurs ½ × 50 × 1² = 25, observed as 0.
A unit spring on atom zero additionally checks the signed gradient on both
sides, including central differences outside the flat region. This avoids
confounding the older position constraint gradient bug. With a low strain
reference two independently supplied terms must add 11 to the baseline
and contribute at separate Cartesian coordinates. Removal, reuse with a new
conformer, the empty strain list, strain setup, and ChemPLP are controls.
The ChemPLP ranking is compared to its own baseline because it separately
accounts for strain. No receptor affinity calibration is inferred.

## Checks

Compiled both tests with `javac -proc:none` against the pin and JUnit, then
ran `java -ea -jar junit.jar execute --class-path <classes:jar> --select-class PoseDihedralTest --select-class IdoRestraintTest`.
Two pin runs and one run each on the release and comparison snapshot gave
five passes and no skips per parent. Both corrected expectations against each
unchanged parent produced exactly two failures, one per finding. Each isolated
overlay with the corresponding corrected expectation passed all five tests.
The combined overlays and both corrected expectations passed all five.
Standalone Java 8 examples changed 1.8 to 1.2 and 0.0 to 25.0 on every build,
both separately and together. Each patch was applied to that source version
before compilation, retaining prior differences in state and rotation logic.
