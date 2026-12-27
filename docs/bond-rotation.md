# Bond rotation, terminal references and predicted torsions

[BondRotationTest](../validation/java/src/test/java/BondRotationTest.java)
calls all 19 public entry points of
[BondRotationHelper](../upstream/openchemlib/src/main/java/com/actelion/research/chem/conf/BondRotationHelper.java),
all four of [TorsionPrediction](../upstream/openchemlib/src/main/java/com/actelion/research/chem/conf/TorsionPrediction.java)
and all 15 of [RotatableBond](../upstream/openchemlib/src/main/java/org/openmolecules/chem/conf/gen/RotatableBond.java).
These checks use the 2026.12.1 pin. SMILES and rigid fragment generation
use seed 42. Fragment optimization is disabled. The test uses the normal
TorsionDB angle initialization and runs in isolation.

## Geometry and state

For a butane strand with the central bond on +X, initial outer
projections are (r, 0) and (1, 0) in the YZ plane. Rotating the first
side through α gives (r cos α, r sin α). Moving the other side instead
gives (cos α, −sin α). Both must yield the same signed angle modulo
2π under [Conformer's convention](../upstream/openchemlib/src/main/java/com/actelion/research/chem/conf/Conformer.java#L214-L240).
The radii 1.1 and 10⁻⁹ Å cover ordinary and nearly axial references.
The six angles cover identity, a quarter turn, a negative turn, both
sides of the ±π boundary and a full revolution. Coordinates, lengths
and wrapped angle errors use absolute tolerances of 10⁻¹² Å or radians.
Exact collinearity and a zero-length axis do not define a dihedral and
are excluded.

An oblique pentane axis parallel to (1, 1, 1) gives a separate check.
The perpendicular offset (1, −1, 0) becomes (−1, −1, 2)/√3 on rotating
the second side by −π/2. The molecule and conformer paths agree.
The former takes the original bond index, the latter an index into the
rotatable bond list. A terminal bond request leaves the molecule alone.
The conformer owns separate coordinates. After an in-place molecule
rotation the coordinate encoding is invalidated explicitly before
checking it against a fresh encoder. The IDCode stays fixed.

The six array setters retain the supplied references. The test supplies
consistent replacements. No automatic synchronization of individual
setters is assumed. After closing the chain into a ring, initialize
rebuilds all lists and the former rotors disappear.

## rotation-001 · disconnected components

The larger-side list is built by complementing the smaller side across
the entire molecule. With butane and a separate oxygen at (4, 1, 0),
a quarter turn moves the oxygen to (4, 0, −1). A sodium ion behaves
the same way. Neither is connected to the rotation axis. The proposal
limits the complement to the component containing the bond.

## rotation-002 · terminal polar hydrogen selection

With the terminal option enabled, implicit ethanol triggers an
out-of-bounds lookup of a second oxygen neighbour. The same happens
for amines, an amide, a diol, and when O–D or O–T itself is selected.
An explicit imine or diazene hydrogen also makes a double bond eligible.
The proposal requires a single bond and two explicit connections at
each end before adding a terminal rotor. Deuterium and tritium can
still be outer references. The change leaves ordinary rotors intact.

Ring, CIP and symmetry helper levels are checked. Six explicit-H
controls cover alcohols, amine, peroxide, acid and amide. The requested
0.8 radian rotation preserves the H bond length. These are mechanical
tests of the selected axes. They make no prediction of barriers or
rates. The option is used by both
[LigandPose](../upstream/openchemlib/src/main/java/com/actelion/research/chem/docking/LigandPose.java#L67)
and [FlexibleShapeAlignment](../upstream/openchemlib/src/main/java/com/actelion/research/chem/phesaflex/FlexibleShapeAlignment.java#L95).

## rotation-003 · linear chains

For CCC#CCC the two terminal sp³ carbons of the extended axis are 1
and 4. Their inward neighbours are 2 and 3. The fallback selector
excludes the opposite endpoint, allowing atom 3 as the outer reference
at 4. In the linear limit its perpendicular projection vanishes.
The expected sequence is 0, 1, 4, 5. The ordinary torsion-ID path
already returns it. The defect is also reached through the fallback
in both classes when one end is a pentafluorosulfanyl substituent.
Both copies of the fallback are changed to exclude the adjacent atom
on the axis. A diyne tests a longer separation.

## rotation-004 · octahedral predictions

Four equivalent equatorial sites spaced at 90° from the first
45° position give 45, 135, 225 and 315°. Instead the third angle is
overwritten and the last remains zero. Its associated range is [0, 0].
The proposal stores the last angle and both limits in slot 3.
Both traversal directions and the default RotatableBond path are
checked. The four equal weights of 25 are retained.

The thirteen further prediction examples record Java defaults for
sp³–sp³, mixed, sp²–sp² and fallback cases, including virtual outer
references. Exact angles, ±15° windows and integer frequencies are
compared without renormalizing rounded weights. These empirical values
are observations. No independent population estimate is inferred.
The fixed 60° option is tested separately from the table-backed route.

## rotation-005 · relevance

Seven atoms in a rotating ethyl group include five ordinary H atoms.
Butane's denominator excludes these H atoms, producing 2 × 7 / 4 =
3.5. Equal halves should give 1.0 under the documented definition.
The candidate counts both sides on the same basis as the denominator,
excluding intervening linear atoms from both sides. The rotation
list still includes all explicit H atoms. Pentane, ether, amine
and alkyne cases cover unequal halves and a longer axis.

## Verification

All 11 targeted Maven tests passed without skips. Standalone JaCoCo
reached the following counts.

| Class | Lines | Branches | Instrumented methods |
|---|---:|---:|---:|
| BondRotationHelper | 191/206 | 98/126 | 23/23 |
| TorsionPrediction | 239/239 | 109/156 | 4/4 |
| RotatableBond | 110/206 | 57/148 | 21/22 |

The observations passed twice on 8b796f0e and once each on 2026.12.2
and 4a80692d. A separate test copy with `PIN = false` failed the five
named cases on each original build. Each isolated snapshot patch
resolved only its own failure. The combined pin and snapshot passed
all 11. Each Java 8 example was compiled and run against all original
builds, its isolated change and both combined builds. Six adjacent
suites for conformers, docking, flexible search, empirical torsions
and shape alignment passed 31 tests on both original and combined pin.
Run `python3 scripts/project.py test-java` for the integrated suite.

An exploratory sweep used 30 structures, a disconnected sodium ion,
implicit and explicit H, both terminal settings and eight permutations
of atom and bond order per input with seed 6801. Across 960 calls the
snapshot had 144 exceptions and 58 invalid axes or outer references.
The combined proposals had none. The original moved the ion on 928
larger-side rotations. All 2,064 rotations on the combined build
preserved the ion and reversed within 10⁻¹¹ Å. A separate comparison
of 25 bonds on 14 molecules found all 25 explicit-H scores above 1
before the relevance correction. All 25 then agreed with the implicit-H
scores and were within range. These checks do not cover every metal
coordination state, axial constraint or fragment symmetry.
