# Native pose refinement

[NativeRefinementTest](../validation/java/src/test/java/NativeRefinementTest.java)
exercises [DockingEngine.refineNativePose](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/docking/DockingEngine.java#L559-L608).
It also checks positional restraints on a rigid LigandPose and the input
identity of a serialized DockingResult. The examples are synthetic
geometry checks. They do not estimate binding affinity.

## Independent expectations

Planar cycloalkanes have 1.53 Å edges, two explicit mirror-related
hydrogens per carbon and center (11, −8, 3) Å. A methane receptor 30 Å
away cannot supply contacts. The remote runs check input-coordinate
preservation, a sentinel after the output buffer, correspondence of every
atom to the original frame within 0.25 Å and reproduction between
different start limits within 1e−8 Å on the high-strain examples.
The first bound allows the initial molecular relaxation. The second
checks numerical agreement of rigid poses from the same geometry.

Moving methane directly above cyclopentane to a height of 5 Å activates
five hydrophobic contacts. For the observed distance interval
3.6 < r < 5.5 Å each contributes −0.4 min(1, 5.5 − r). Each carbon
also contributes 25 max(0, displacement − d)², with displacement measured
from the remotely relaxed position. The returned energy must reproduce
their sum within 1e−10, allowing for coordinate transforms and summation.
At d = 0 and 0.2 Å a positive penalty remains. At d = 1.5 Å all five
contacts reach the plateau, giving −2 and no penalty. These calls reuse
the engine and change the allowed displacement. The energies are
evaluated at the returned positions without assuming a particular
optimizer trajectory or a global minimum.

For LigandPose, a regular six-membered ring has radius 1.53 Å. Rotation by
t about the ring normal sweeps a chord of length 3.06 |sin(t/2)|. Adding
an axial translation z gives each carbon displacement
hypot(3.06 sin(t/2), z). Twelve states cover both signs of rotation,
zero and mixed motion, the 0.5 Å allowance boundary and the quadratic
penalty outside. Only the six carbons contribute. Removing constraints
eliminates the penalty, and resetting the state restores all coordinates.
The test concerns energy. The [known gradient issues](dock-ranking.md)
remain separate.

Replacing the input of a neutral methylamine pose with methylammonium
preserves the pose, score and contribution through encoding and decoding.
Both scoring enum names round-trip and an unknown name is rejected.

## docking-014 · A missing reference at the start limit

The native refinement loop minimizes a conformer, adds it to a set, then
checks the start limit before reading its energy. At one start the
reference stays at Double.MAX_VALUE. With several starts a new minimum
at the limit is ignored. No in-tree call to this public method was found.

A separate calculation uses freely minimized MMFF94S+ conformers at
dielectric constant 80. The conformers come from OCL with a 100-conformer
budget and default seed 12345. Their final heavy-atom displacements stay
below the 0.5 Å reference restraint allowance. An independent invocation
of the same force field evaluates each returned pose. These are internal
consistency checks. The force field, conformer generator and conformer
ordering are shared dependencies. No claim is made that a particular
conformer must occur fourth under other sampling settings.

For this optimization objective a strain difference above the cutoff
contributes the full difference. The cutoffs are 10 for ChemPLP and 20 for
IdoScore. The [ranking convention](dock-ranking.md) is separate.
The following values are rounded pin observations and predicted corrected
energies. The checks use unrounded differences with 1e−7 absolute tolerance
for minimizer convergence and coordinate transforms.

| Planar ligand | Start limit | Pin | Including final energy |
|---|---:|---:|---:|
| Cyclopentane, both scorers | 1 | 0 | 0 |
| Cyclohexane, both scorers | 1 | 0 | 24.423859 |
| Cyclohexane, both scorers | 3 | 24.423859 | 24.423859 |
| Cyclooctane, ChemPLP | 4 | 100.786249 | 102.226745 |
| Cyclooctane, ChemPLP | 5 | 102.226745 | 102.226745 |

The cyclohexane energy at the returned coordinates is about 20.862926.
The first relaxed reference is about −3.560934. Both generated references
are available with the cap of three. In cyclooctane the fourth reference
lowers the minimum from about 13.580225 to 12.139728.

The proposed change moves the native limit check below the minimum
update. It preserves the sampled set and number of minimizations.
A changed reference can change both the reported energy and the optimized
coordinates on flexible inputs. Empty conformer sets are outside this
change. The separate shape-search loop starts with an unconstrained
reference and is left untouched. The proposal awaits review.

## Replay

Use JUnit Console with `-ea` and `--select-class NativeRefinementTest`.
On 8b796f0e, 2026.12.2, 4a80692d and the local merged165 comparison build,
the pinned checks pass 6/6. The corrected expectations on each unchanged
build fail only firstConformer and lowerFourthConformer. The isolated
change passes 6/6 on each, including the overlay on merged165.
The Java 8 example in the draft uses an empty binding site and prints
0.000000 then 24.423859 before the change and 24.423859 twice after it.

Two additional pin runs randomized method order with one and eight
active processors. Both passed 6/6. Replacing the forwarded displacement
allowance with a constant 1.5 Å failed only contactAndRestraint. Combined
with the existing docking, metal coordination, Ido restraint and pose
dihedral checks, 45/45 tests passed on the pin and on the isolated change
using the corresponding expectations.
