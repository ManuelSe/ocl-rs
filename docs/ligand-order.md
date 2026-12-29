# Ligand coordinates during hydrogen sorting

## Direct pose construction

[LigandOrderTest](../validation/java/src/test/java/LigandOrderTest.java)
uses a fresh water molecule with oxygen at the origin and the two H
atoms at (1,0,0) and (0,1,0) Å. The receptor and binding site are
empty. Both ligand bonds are 1 Å and form a right angle. The
[water calculation](mmff-inputs.md) gives 3.66104768 kcal/mol.
With reference zero this is below both the 10 kcal/mol ChemPLP
threshold and the 20 kcal/mol IdoScore threshold. Both objectives
should be zero.

If H is entered before O, the pin places oxygen 1 Å from the origin in
the pose. One O–H length becomes √2 Å and the angle becomes 45°. Both
objectives are 120.83546490493865. The unprepared oxygen-first control
and all three oxygen positions with neighbours, rings or CIP prepared
**before capture** give zero. The four fresh failures and 20 controls
are reproduced on 8b796f0e, 2026.12.2 and 4a80692d.

[Conformer](../upstream/openchemlib/src/main/java/com/actelion/research/chem/conf/Conformer.java)
copies the coordinates immediately and keeps a reference to the graph.
[LigandPose](../upstream/openchemlib/src/main/java/com/actelion/research/chem/docking/LigandPose.java)
creates a BondRotationHelper before initializing the scoring engine.
Fragment discovery prepares the neighbours. In
[ExtendedMolecule](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedMolecule.java)
the resulting hydrogen swaps affect atoms and bonds in the graph.
The conformer's arrays stay in the former order. By the time the MMFF
constructor is called the graph is sorted. The constructor correction
alone cannot infer the previous permutation.

The docking-018 proposal leaves prepared molecules and identity
permutations on the current path. For a changing order a private
LigandPose helper uses both maps on a copy. This keeps a sibling pose
on its original graph. Unset bond torsions are skipped because passing
−1 to the setter would store 359°. Name, energy, likelihood and the
enantiomer flag are preserved. A cached torsion descriptor is not
transferred to a different order. No public API addition is needed.

**Ownership matters.** On the detached path, access the live pose via
`getLigConf()` for further edits and constraints. A restraint attached
to the original conformer retains that original reference. In the
usual DockingEngine path, the conformer is already prepared. These
cases concern direct public construction. They do not establish a
change in docking performance. Query fragments and molecules changed
between capture and pose construction are outside the proposed fix.

## Independent order checks

[ReviewPoseOrder](../validation/differential/ReviewPoseOrder.java) uses
all 720 methanol atom permutations, five cyclic bond orders, both
ordinary and singly deuterated molecules, fresh and CIP-prepared inputs
and both StereoMolecule and Molecule3D. All 28,800 cases use labelled
sites and bonds. Expected positions follow the labels through a
reflection and translation separate from molecular coordinates.
The test also checks the original shared molecule, unset and set
torsion slots, isotope mass, pose metadata, round-trip pose state
and subsequent coordinate edits. The Molecule3D arm checks atom names,
partial charges, ligand flags and the covalent ligand flag.

| Input | Cases |
| --- | ---: |
| Prepared | 14,400 |
| Fresh, no moves | 168 |
| Atom order changes alone | 2,712 |
| Bond order changes alone | 672 |
| Both change | 10,848 |

On the original versions, 13,560 cases misplace coordinates and
11,520 assign a torsion label to a different bond. Every moved
case also changes the graph shared with the sibling. All checks
passed on the isolated change and on top of combined tree 84514cff.
A prototype using a plain compact copy lost Molecule3D metadata
in 7,116 cases and was discarded. Ten injected changes were rejected.
They omitted one of the maps, retained the unset slot as 359°,
copied stale molecular positions, lost one of three metadata fields,
tested only one permutation for identity or shared coordinate objects.
These local controls are separate from the main mutation count.

## MMFF and scoring interactions

[ReviewWater](../validation/differential/ReviewWater.java) covers all
six atom orders, the fresh input and three preparation levels, all
eight subsets of fixed atoms and all three MMFF variants. Every
minimization must retain each specified coordinate in caller order.
With a movable atom the energy must fall. With all atoms fixed,
the projected gradient is exactly zero. Independently recompute the
energy before and after from the molecular geometry. Also check
implicit carbon rejection and the atom reported by an added external
position restraint. Fixed indices and current positions use caller
order. Explicit state arrays still use internal order.

The 48 ChemPLP and IdoScore poses span all orders and preparation
levels. Stretch the x-axis O–H bond to 1.35 Å after initialization.
The energy is now 48.04240205 kcal/mol. Compare all nine Cartesian
components against central differences of the analytical expression
using a 10⁻⁶ Å step and absolute threshold 10⁻⁶ kcal/mol/Å. The
ChemPLP strain report must give that energy less 10 kcal/mol. Reset
the pose and translate it by 0.5 Å. Its sole heavy atom restraint
with radius 0.25 Å and spring constant 50 must add 1.5625 kcal/mol.
This checks scalar work on the live pose separately from the known
restraint derivative discrepancy on the pin.

All 16 combinations of the following drafts were tested on 4a80692d,
then repeated with docking-018. Counts indicate mismatches without
each correction and are not additive.

| Draft | Checks affected |
| --- | --- |
| force-009 | 96 of 576 initial energies and coordinate maps, three fresh implicit carbon inputs |
| force-007 | 72 all-fixed minimization statuses |
| force-group-010 | 576 reported restraint references |
| docking-group-013 | 48 gradient vectors and 24 ChemPLP strain reports |
| docking-018 | Eight initial geometries and inactive objectives, eight stretched objectives |

With docking-group-013 alone eight gradients and four strain reports
still disagree on unsorted inputs. Adding docking-018 removes those
failures. With docking-018 alone the original derivative scaling
and stale strain reporting remain. All 576 fields, 12 carbon inputs
and 48 poses passed with all five changes and on the supplemented
combined tree. The two startup checks can be reviewed together.
Reporting, scoring and the conformer's ordering have distinct causes.

## Reproduction

With JDK 21 set CP to the test library, optionally with compiled
candidate classes first. Run each program in a fresh JVM.

```sh
out=$(mktemp -d)
javac -proc:none -cp "$CP" -d "$out" validation/differential/ReviewWater.java \
    validation/differential/ReviewPoseOrder.java
java -ea -Xmx192m -cp "$out:$CP" ReviewWater
java -ea -Xmx192m -cp "$out:$CP" ReviewPoseOrder
```

The strict runs reject residual mismatches. Pass `observe` to report
historical outcomes. The two JUnit tests run in the normal Java
suite. Corrected expectations switch only the fresh observation.
The 73 adjacent tests across 18 classes passed before and after
the change in each of the four builds, using the matching recorded
or corrected expectations. The first ad hoc run lacked Gson and
used pin expectations for four already corrected behaviors. The
rerun included Gson and applied the existing ConformerApiTest and
ConformerSetAuditTest corrections on the release and parent, and
the corresponding full set on the combined tree.
