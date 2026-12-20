# Standardization and protonation audit

`StandardizationAuditTest` uses hand-written SMILES and constructed graphs.
All operations here mutate their molecule except the IDCode entry point,
which decodes a new one. No pH argument, measured equilibrium or pKa model
is involved. There is no general assertion of idempotence.

## Distinct operations

- `MoleculeStandardizer.standardize` is used with mode 0 by
  `SynthonReactor` and with `MODE_GET_PARENT` by `CreatorMolDistHistViz`.
  It can remove small fragments and isotope information before repairing
  functional groups, normalizing ambiguous bonds and calling
  `ExtendedMolecule.canonizeCharge(true, true)`. It then tries to balance
  residual charges. Counterions are added only on request. Strict mode
  throws for an unresolved charge after attempted edits. No rollback is
  assumed.
- The one-argument `canonizeCharge` preserves net charge. It can remove
  equal positive and negative charges by proton transfer. With its second
  argument true, loss or gain of protons can also change net charge.
  `MoleculeNeutralizer.neutralizeChargedMolecule` is a separate path used
  by `CanonizerUtil` for parent structures. Its return value is documented
  as the remaining overall charge.
- `DockingUtils.assignLikelyProtonationStates` applies the local rules in
  `AtomFunctionAnalyzer` and adds explicit hydrogens. These are heuristic
  structures for docking. A neutral input to standardization need not have
  these same charges. The tests supply ring helpers first and use examples
  with unambiguous competing sites under these rules.

## Independent controls

`chargeModes` checks the one-proton change for acetate and dimethylammonium,
net-zero proton transfer in glycine, rejection of unbalanced inputs and
the persistent cation in tetramethylammonium. Formal charges are summed
over all explicit atoms. Hydrogen counts include both explicit atoms and
implicit H. For a single proton gain or loss without other edits the
change in hydrogen count must equal the change in charge. Heavy atoms,
isotopes, atom maps and pairwise bond orders are compared where expected
to be preserved.

`saltsAndCovalentBonds` builds metal–oxygen single bonds directly to
avoid parser normalization. Li, Na and K give one methoxide each, Mg and
Ca give two. Carbon–oxygen bonds remain. The halogen panel compares
covalently bound F, Cl, Br and I carrying erroneous negative charge with
free halide counterions. Sodium acetate is checked with and without
fragment stripping. `addedCounterions` checks both signs and magnitudes
one and two. The counterions must be disconnected, monovalent and exactly
sufficient for neutrality.

`parentFlags` compares mode 0, largest fragment, isotope removal and both
flags on labelled lactic acid with sodium. Stripping sodium permits a
neutral acid. The retained stereocentre is compared to separately written
enantiomers. The IDCode plus coordinates route is a metamorphic check.
`groupNormalization` exercises acyclic amide repair and a ring control,
isocyanide versus nitrile, polar sulfoxide, nitro charge separation and
restoration of a quaternary ammonium charge.

`dockingProtonation` checks every heavy site before and after assignment.
The total H expectations are counted from the written neutral structures
and adjusted by the indicated proton transfers.

| Structure | Expected charged sites after docking preparation | H |
|---|---|---:|
| Glycine | ammonium and carboxylate | 5 |
| Serine | ammonium and carboxylate, neutral alcohol | 7 |
| Aspirin | carboxylate, neutral ester | 7 |
| Lidocaine | protonated tertiary amine, neutral amide | 23 |
| Paracetamol | neutral amide and phenol | 9 |

## Reproduced discrepancies

### standardization-001 · Order of charge summation

`chargedFragmentOrder` starts with `[O-][N+](=O)[CH2-]`. The neutralizer
gives neutral nitromethane but returns +1. Adding acetic acid triggers
an extra deprotonation and gives a net charge of −1 with zero reported.
In `chargeSumControls`, carbon first gives zero as expected. A neutral
nitro group and permanent ions are also checked. Ring and full helpers
give the same discrepancy.

A charged fragment can be neutralized at a later atom while the initial
charge sum is still being accumulated. Summing first restored agreement
with the independent formal-charge count and spared the acetic acid.

### standardization-002 · Protonation of negative nitrogen

`strictAzide` starts from `[N-]=[N+]=[N-]` with charge −1. Mode 0,
strict mode and strict mode with counterion addition all return normally
with charge +1 and two hydrogens. A net charge of +1 violates the strict
mode contract. In `azideControls`, the preceding charge canonicalization
leaves the original anion intact. Sodium azide and methyl azide remain
balanced. A separate neutral methylamine accepts one proton in the
presence of tetrafluoroborate.

The basic nitrogen predicate accepts a negative nitrogen. The standardizer
sets its charge to +1 while adding only one unit to the running total.
Incrementing the atom charge by one restored a neutral product with one H.

### standardization-003 · Explicit carboxyl hydrogen

`explicitAcidProton` retains an explicit O–H bond in protonated betaine
using `MODE_MAKE_HYDROGEN_EXPLICIT`. Strict standardization assigns −1 to
the oxygen but leaves both C–O and O–H single bonds. Charge decreases
while the H count stays at 12. The implicit proton control in
`acidControls` gives 11 H and one bond to the negative oxygen. Separate
controls cover a neutral free acid and a deuterium label.

Removing the selected plain explicit proton and refreshing neighbours
restored the implicit result. A second explicit hydrogen on methanol
remained bonded. Local patch checks also verified that a mapped proton
is skipped and that two acid copies can both be processed. The patch
does not define a general policy for removing mapped atoms.

## Verification

Run the validation Maven project with `-Dtest=StandardizationAuditTest test`
and `-Docl.jar` pointing to the selected build. All 12 methods passed twice
without skips on both the project pin
`8b796f0e9e24d0e216baf42419806ed62f863ccf` and comparison build
`2d39ecf3a22dc46549cd3f963e3bfa919c16ac6c`. Three methods characterize
observed discrepancies pending review. Each proposed patch was compiled
separately against the comparison build and checked with its corrected
expectations and nine controls. All 12 methods also passed together with
the combined patches and corrected expectations. These are local checks
and do not grant independent scientific approval.
