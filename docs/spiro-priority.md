# Pseudoasymmetry at a spiro junction

[SpiroPriorityTest](../validation/java/src/test/java/SpiroPriorityTest.java)
extends the [independent spiro reaction panel](spiro-rxn.md) with synthetic
neutral molecules. It tests molecular identity and priorities outside the
reaction formats. No held-out data were used.

## Independent assignment

Two saturated rings with four to seven atoms each share one carbon.
Ring A has a CH(F) on each side of the junction. The intervening atoms
are methylenes. In ring B an oxygen and a methylene flank the junction.
Oxygen has highest priority there. On the three carbon neighbours,
F,C,H on each CH(F) outranks C,H,H on the methylene. At each CH(F)
site the order is F, junction, outward carbon, H. The junction has
O,C,C when viewed from the site. Both the incoming site and the one
with the ring closure have an odd permutation of their priority order
in the written SMILES. Thus @ gives R at either end of ring A.

When those sites agree, the two ring A paths are equivalent. The
junction has no independent configuration. The RR and SS molecules
are enantiomers. When the sites disagree, the R path takes precedence
over the S path under the same Rule 5 comparison as in the [open-chain
panel](pseudo-stereo.md). Reflection reverses the orientation and
exchanges the paths, so each of the two junction configurations gives
a meso structure. Use the OCL R and S flags for r and s. A lowercase
descriptor does not require the OCL pseudo parity flag.

With ring digits 12 at the junction and the oxygen written first in
ring B, the SMILES neighbours in order are right, methylene, left,
oxygen. For a higher-priority left site this gives 3,4,2,1. The odd
permutation means @ assigns r. Reversing the digit order, starting
the ether ring from the other end, exchanging R and S sites or
reversing the junction marker each inverts the assignment.

## Executable controls

- All 16 size pairs, four site assignments, three junction marker states
  and four writing orders give 768 SMILES. The predicted partition has
  80 identities. Each pair of sizes contributes RR, SS, r, s and one
  structure unspecified at a stereogenic junction. Check decoded
  parities and labels at the corresponding canonical indices. Reject
  splits within a class and collisions between classes.
- On the 64 defined opposite-site inputs with five atoms in ring B,
  label each CH(F) carbon with carbon-13 separately. The labelled path
  now has priority regardless of hand. Check the chiral structure,
  decode with its mass, then remove the label and recover the original
  assignment and IDCode. This gives 128 edits and 128 restorations.
- The geometric panel uses two perpendicular pentagons. For a CH(F)
  site take the determinant of F, junction and adjacent carbon vectors
  relative to that site, with the implicit H on the opposite side.
  The determinants are +2.53707 and −2.53707 Å³ when both F atoms have
  positive z. Reflecting either F through its ring negates its sign.
  The determinant of O, left and right relative to the ether ring's
  adjacent methylene is +10.469072 Å³ before reflecting the ether ring.
  Compare all eight sign combinations with the SMILES expectations in
  two atom and bond index orders. These coordinates encode parity only.

## Evidence

Run `python3 scripts/project.py test-java` after setup. Three isolated
JUnit tests passed twice on 8b796f0e and once each on 4a80692d and the
combined build at 5ed037f82. Lowering the R comparison rank below S in
a disposable Canonizer changed the expected junction flag in the
four-membered pair from R to S and failed the direct CIP assertion.

A separate development replay compared all 896 original and labelled
structures with RDKit 2025.09.3. Clear the cached CIP atom properties
and run AssignCIPLabels on each structure. The junction assignments were
512 absent, 128 r, 128 s, 64 R and 64 S. Canonical SMILES and Java IDCodes
gave the predicted 80 unlabelled and 16 labelled classes. No toolkit
outputs supply the expected labels. The panel avoids competing pairs
of stereogenic ligands and makes no general Rule 4b claim.
