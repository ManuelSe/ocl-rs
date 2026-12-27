# Oxidation states and electronegativity

[ExtendedMolecule.getOxidationState](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedMolecule.java)
is also used by [SSSearcher](../upstream/openchemlib/src/main/java/com/actelion/research/chem/SSSearcher.java)
for the oxidation-state atom query. Run `python3 scripts/project.py test-java`
from a configured checkout. The tests separate the chemical balance
checks from pinned behavior and the three candidate fixes.

## Independent molecular balances

[OxidationStateAuditTest](../validation/java/src/test/java/OxidationStateAuditTest.java)
specifies a vector of oxidation states in SMILES heavy-atom order,
a total H count and a molecular charge for each of 42 structures.
Check the parser's representation and a second preparation with H
expanded. The second must have no implicit H. Add the states of
explicit atoms and account for any remaining implicit H in the
first preparation. The resulting sum must equal the input charge
in both runs. Counts and states are integers and require exact equality.

The assignments use formal charge followed by electron allocation.
A bond between like atoms contributes zero. In the examples with
unlike atoms, give each bonding pair to the more electronegative
element. Its contribution is −1 there and +1 on the other atom.
A multiple bond contributes once per pair. The hydrogens are +1,
except for those in borohydride, tetrahydridoaluminate and silane,
where they are −1.

| Example | Selected states | Independent check |
| --- | --- | --- |
| Methane → methanol → formaldehyde → formic acid → CO₂ | Carbon −4, −2, 0, +2, +4 | Each step raises the carbon oxidation state by two |
| Ethanol → acetaldehyde → acetic acid | Second carbon −1, +1, +3 | The methyl carbon stays −3 |
| Peroxide | Each oxygen −1 | The O–O bond contributes zero |
| Oxygen difluoride | O +2 and both F −1 | Fluorine receives both O–F bonding pairs |
| Carbon monoxide | C +2 and O −2 | Formal charges −1 and +1 plus a triple bond |
| Ammonium | N −3 and four H +1 | Total +1 despite the positive formal charge on N |
| Nitrate | N +5 and three O −2 | The full sum is −1 |
| Borohydride | B +3 and four H −1 | The full sum is −1 |

## Element and local graph conventions

[Molecule](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Molecule.java)
distinguishes a categorical electronegativity predicate from its
numeric scale. The tests cover the static and indexed predicates
on elements 1–118, including the explicit noble gas set through Rn
and the electropositive cutoff at 103. They also cover inclusive,
mixed and exclusion atom lists. A bridge query excludes an otherwise
electronegative neighbor from the neighbor count. Its single bond
still contributes one to the observed Hendrickson Z-value.

The neighbor count and Z-value are checked separately for eight
environments. For nitrile carbon, one nitrogen contributes three.
One delocalized N neighbor contributes one after truncation. Two
in 1,3,5-triazine contribute three. Changing the aromatic correction
to add one per delocalized neighbor failed only
`neighborsAndBondOrders` in the isolated mutation run.

The explicit phosphorus rule ignores attached H, giving zero for P
in phosphine. Xenon in XeF₂ receives zero under the noble-gas rule.
In pyridine the two carbons adjacent to N each receive zero and N
receives −3. The local integers with five H sum to −1 for the
neutral molecule. These conventions are retained as observations
outside the independent balance panel. The candidates preserve them.

The numeric electronegativity array has 103 entries, indices 0–102.
No and Lr take the electropositive path in single bonds to carbon.
Rf, Cn and Og are real element labels beyond the electropositive
cutoff. Their single bonds to carbon reach an out-of-range array
access from either endpoint. The same exception occurs in separate
probes for the R1 and R group labels and the Ala residue label.
Those labels represent no single element. The public method specifies
a helper precondition but gives no numeric-domain contract or
electronegativity fallback. These synthetic boundary cases record
the exception. A missing-data policy remains open.

## Reproductions and candidate scope

- [OxidationHelperTest](../validation/java/src/test/java/OxidationHelperTest.java)
  covers oxidation-001. Build methanol directly to avoid helpers
  prepared by parsing. With the documented `cHelperNeighbours`,
  both endpoints throw NullPointerException when the ring set is
  accessed. Simple ring detection also gives +1 instead of the full
  helper result of zero for one ortho carbon in a Kekulé pyridine.
  The candidate requests full ring helpers before consulting
  delocalization. Methanol, formaldehyde after a bond-order change
  and pyridine are checked at four higher levels.
- [OxidationIsotopeTest](../validation/java/src/test/java/OxidationIsotopeTest.java)
  covers oxidation-002. Explicit isotopes and custom-labelled H
  remain in the relevant neighbor list while also contributing to
  `getAllHydrogens`. The pin gives oxygen −4 in D₂O. A substructure
  query for oxygen at −4 matches and one for −2 misses. Skipping H
  in the subsequent neighbor loop reverses both outcomes and gives
  −2. The 256 combinations vary C, N, O, Si or P, retained H count,
  label or isotope, and four helper levels. Even an ordinary H bound
  through a single bond to Na is retained. The pin gives Na +2 and
  the candidate gives +1.
- [OxidationHydrogenTest](../validation/java/src/test/java/OxidationHydrogenTest.java)
  covers oxidation-003. A free H ion has no bond contribution.
  H–H also contributes zero irrespective of isotope. The pin instead
  gives zero for free H⁺ and H⁻ and +1 on each ordinary H in H₂.
  The candidate uses formal charge for these cases. Test 12 isolated
  mass and charge combinations and 16 ordered isotope pairs under
  three levels of helper preparation. A further 24 bonds to eight
  unlike elements retain the original sign rule.

All ten methods passed on 8b796f0e twice, 2026.12.2 and 4a80692d.
Each original failed exactly the three affected methods with the
corrected expectations substituted. Each isolated patch with its
own corrected expectations and all three patches together passed
on all three builds. The original and corrected bodies of the tests
differ only in the pin selector. These are local verification results,
pending independent review.
