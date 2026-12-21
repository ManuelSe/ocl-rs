# Potential ionization sites

Run `python3 scripts/project.py test-java` after setup.
[IonizationAuditTest](../validation/java/src/test/java/IonizationAuditTest.java)
contains eight methods and uses synthetic SMILES. Each call starts with a
fresh detector. The official feature rules are heuristic. These experiments
do not estimate pKa, physiological charge populations or equilibrium
constants.

## Entry points and assumptions

- [FeatureCalculator](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/pharmacophoretree/FeatureCalculator.java)
  copies the positive and negative sets from
  [IonizableGroupDetector2D](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/pharmacophoretree/IonizableGroupDetector2D.java)
  into two per-atom channels. Check the sets and every row independently.
  [PharmacophoreTreeGenerator](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/pharmacophoretree/PharmacophoreTreeGenerator.java)
  adds H before calling the calculator. Neither direct detector documents
  that restriction.
- [MolecularVolume](../upstream/openchemlib/src/main/java/com/actelion/research/chem/phesa/MolecularVolume.java)
  uses [IonizableGroupDetector](../upstream/openchemlib/src/main/java/com/actelion/research/chem/phesa/pharmacophore/IonizableGroupDetector.java).
  Verify center membership, uniqueness, coordinates and signs. Both detectors
  maintain group membership across calls. Reusing instances after edits
  is outside this panel.
- [AtomFunctionAnalyzer](../upstream/openchemlib/src/main/java/com/actelion/research/chem/AtomFunctionAnalyzer.java)
  is used with different charge policies. For a deprotonated carboxylate
  the 2D fallback marks the charged oxygen. The PheSA point remains at
  carbon. Preserve this distinction, including for zwitterionic glycine.

## Pinned discrepancies

Use fresh molecules with rings, CIP, simple symmetry and stereoheterotopic
symmetry helper requests. Where H atoms are added, use the tree generator's
preparation order with CIP before adding H. All three issues reproduce
on 8b796f0e, 24c640de and 8172df5a. The committed assertions characterize
the pin. Separate controls and corrected comparisons are retained in the
review app.

| ID | Independent expectation | Pinned result and candidate correction |
|---|---|---|
| ionization-001 | The two oxygen neighbours of the formic acid carbon suffice for the carboxyl group. | Both detectors access neighbour 2 with implicit H. PheSA also throws for formate. Delay the third lookup until the first two fail to identify the other oxygen. |
| ionization-002 | A water oxygen has no heavy neighbour. Adding water to methylamine must preserve its positive feature. | The 2D oxygen scan reads neighbour 0 on an empty list. Guard that scan while retaining the formal-charge fallback for hydroxide. |
| ionization-003 | In `C=NCN` neither carbon has both a C=N and a C–N bond. Reversing the order cannot create an amidine. | A double bond counted for the imine carbon carries into the next candidate in 2D. Reset the count per carbon as already done in PheSA. |

Explicit H supplies extra neighbour slots and avoids the first two
exceptions. It does not prevent the third discrepancy. Six SMILES
spellings of the separated imine and amine have identical constitutional
identity. Both nitrogen atoms meet the pin's individual basic nitrogen
rules. The 2D channel incorrectly moves to the saturated carbon in two
spellings. The 3D detector consistently marks both nitrogens.

## Independent challenges

A local sweep recursively exchanged atom indices with `swapAtoms` and
bond indices with `swapBonds` independently, restored each exchange
on return, requested CIP and required the original IDCode at every leaf.
The expected sets refer to atom roles in the permuted molecule. The
three changes together passed all 594 two-dimensional comparisons
on each revision. Each isolated change corrected only its own failures.

| SMILES | Orders | Original failures | Expected positive or negative feature |
|---|---:|---:|---|
| `OC=O` | 12 | 12 exceptions | Negative on carbon |
| `CN.O` | 6 | 6 exceptions | Positive on nitrogen |
| `C=NCN` | 144 | 36 wrong sets | Both nitrogens positive |
| `CN=CN` | 144 | 0 | Positive on amidine carbon |
| `NC(=N)C` | 144 | 0 | Positive on amidine carbon |
| `OC(=O)C` | 144 | 0 | Negative on carbonyl carbon |

The 2D and 3D controls also cover amine protonation, phosphoric and
sulfonic acids, ester, amide and nitrile negatives, adjacent opposite
charges in nitro and disconnected ions. A calcium ion contributes one
positive feature despite formal charge +2. For tetrazole place the four
nitrogens at (i, i², 1−i) for i from 1 to 4. Their mean is exactly
(2.5, 7.5, −1.5). Two tautomers and a tetrazolate reproduce that point
after [ChargePoint](../upstream/openchemlib/src/main/java/com/actelion/research/chem/phesa/pharmacophore/pp/ChargePoint.java)
copying and text decoding. Dividing by the number of other nitrogens
instead of the total made only the centroid method fail.

The eight methods passed twice on each original JAR. With corrected
expectations five passed before changes, six with each isolated patch,
and eight with all three changes. No methods were skipped. Open questions
include overlapping polyacid groups, competing tautomers and explicit
isotopic H.
