# StructureCalculator crop and ligand selection

[StructureSelectionTest](../validation/java/src/test/java/StructureSelectionTest.java)
checks [the Java implementation](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/descriptor/flexophore/calculator/StructureCalculator.java)
using synthetic inputs. The two proposals affect different public methods. No active
calls to either method were found elsewhere in the checked OCL source. Both proposals
await review.

## structurecalc-006 · Spherical cropping

The test contains a ligand C≡N with nitrogen-15 at (2,0,0) Å, a receptor C–O pair
at distances 3 and 1.5 Å respectively, and a chloride at (0,2,0) Å. At radius 2,
the ligand and chloride belong in the result. The receptor oxygen has lost its
only neighbour and should be omitted. This follows the existing distinction between
an atom already isolated on input and one isolated by cropping.

| Radius in Å | Selected atoms after cleanup |
| --- | --- |
| Negative, zero or 0.9 | None |
| 1 or 1.99 | None, all selected atoms lost their neighbours |
| 2 | C≡N and chloride |
| 3 | All atoms |

The unchanged code fails at `getAllConnAtoms` on a newly populated result for
each nonempty initial selection. Neighbour, ring and CIP helpers on the input
cannot initialize that result. It also reconstructs bonds from numeric orders,
which are not interchangeable with stored bond types.

The proposal prepares neighbours on a copy, determines the inclusive distance mask
and marks all exclusions before deleting any atoms. This requires a full copy even
for a tiny crop. The checks include common translation by (2,−3,5), the original
name and Crop suffix, an independent auxiliary map and coordinate ownership.
The inactive `cropLigand` placeholder is outside this change.

## structurecalc-007 · Ligand extraction

With a rigid component present, the original starts with the complete complex,
then appends every marked ligand atom. The five-atom fixture becomes seven atoms.
If a rigid receptor atom is first, `getNMovables` also sorts the original molecule.
A second call can then see a different input order.

The proposal scans the RIGID flags without sorting. If any atom is rigid, only
LIGAND atoms remain in the copy. A completely rigid system with no ligand yields
an empty result. The historical all-movable fallback keeps the entire molecule,
including any unmarked movable atoms. Null input still throws. Both ligand orders
are checked by mapping indices back to the supplied graph and comparing exact
atomic numbers, masses, charges, flags, partial charges, atom names, coordinates
and induced bond types.

Placement controls start with a one-atom ligand at the origin. `insertLigand`
recenters only beyond 5 Å. Replacing a ligand without specifying a center reuses
its previous center, while a null replacement removes it. `getFragmentMatches`
uses movable targets, treats carbon as a wildcard and ignores bond order.
These observations describe the conventions of this API.

## Compatibility and verification

The ordinary Molecule3D deletion rules apply at a cut. With a C–N⁺–O⁻ chain,
excluding the oxygen neutralizes the nitrogen in the copy. The source charge
remains +1. This is the library's bipolar-bond handling. No new protonation
or charge model is proposed.

A supplemental panel used C–O–D as ligand and a rigid nitrogen in all 24 atom
orders, preceded by 0, 7 or 50 rigid chlorine atoms at least 20 Å away. With C,
O, D and N on x at 0, 1, 2 and 3 Å, both a radius-2 crop and ligand extraction
retained the three labelled atoms and two bonds. All 144 checks passed on the
two isolated changes combined and again with the earlier [Molecule3D changes](molecule3d.md).
The second run included integer-array PPP metadata. The legacy compression code
still needs molecule3d-003 for that field on shifted atoms. As in the existing
copy constructor, arbitrary auxiliary values may be shared. The tests do not
certify all query or stereo cases across covalent cuts.

Run `mvn -Dtest=StructureSelectionTest test` in `validation/java` with the
configured pin. For the candidate checks a separate test copy changes only
`PIN` to false. Each proposal was compiled with `javac --release 8` and tested
with assertions enabled through JUnit Console. The source is identical on pin
`8b796f0e`, release 2026.12.2 and snapshot `4a80692d`.

| Expectations and classes | Passed on each build |
| --- | ---: |
| Original observations, pin repeated | 6/6 |
| Corrected assertions on unchanged code | 4/6 |
| Each isolated proposal | 5/6 |
| Both proposals | 6/6 |

The two draft examples respectively changed from a null neighbour-array exception
to coordinate 2.0 and bond order 3, and from five atoms with two bonds to two atoms
with one bond. Isolated and combined outputs agreed on all three builds. The pin
regression panel passed 47/47 on each of four class paths with matching assertions.
These were the unmodified parent, the two selections, all seven StructureCalculator
proposals, and all seven with the six Molecule3D changes.
