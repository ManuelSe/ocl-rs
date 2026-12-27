# Lone pairs, coordinating ligands and SMILES

[DativeStereoTest](../validation/java/src/test/java/DativeStereoTest.java)
uses synthetic molecules, seed 42, exact graph checks and explicit marker
permutations. These small graphs exercise representation. Neither chemical
stability nor particular coordination geometries are assumed.

## Root lone pairs

**No upstream defect was established for the root convention.** There is
a real risk of exchanging configurations when software is switched.
The [Daylight SMILES description](https://www.daylight.com/dayhtml/doc/theory/theory.smiles.html)
explains hydrogen placement at a root. The [OpenSMILES tetrahedral section](https://github.com/timvdm/OpenSMILES/blob/master/opensmiles.asciidoc#L678-L733)
defines local ordering, ring digits and bracket hydrogens. Neither resolves
the ordering of a lone pair at the root. The first-position convention is
proposed in [IUPAC SMILES+ issue 26](https://github.com/IUPAC/IUPAC_SMILES_plus/issues/26).
That issue remains open. The [IUPAC P-93 priority convention](https://iupac.qmul.ac.uk/BlueBook/P9.html)
for a phantom ligand addresses assignment of descriptors. It does not
determine the traversal order of a text format.

[SmilesParser.THParity](../upstream/openchemlib/src/main/java/com/actelion/research/chem/SmilesParser.java#L1606)
uses the centre's written position for the virtual neighbour.
[IsomericSmilesCreator](../upstream/openchemlib/src/main/java/com/actelion/research/chem/IsomericSmilesCreator.java#L921)
uses the same convention. For a root with three ligands the order is lone
pair, A, B, C. Starting with A instead gives A, lone pair, B, C. One swap
requires one marker reversal to retain the same hand. Ring closure digits
occupy their written positions. Re-rooting across two slots requires no
reversal. With four real ligands there is no lone-pair slot.

For each root below, the second column gives the equivalent OCL spelling.
The comparison used canonical strings **within** each toolkit, including
the alternative obtained by replacing `@@` with `@` in that column.

| Root | Equivalent in OCL | Open Babel 3.1.1 | RDKit 2025.09.3 |
| --- | --- | --- | --- |
| `[S@](=O)(C)CC` | `O=[S@@](C)CC` | same pair | matches alternative |
| `[S@+](C)(CC)C(C)C` | `C[S@@+](CC)C(C)C` | same pair | matches alternative |
| `[P@](C)(CC)C(C)C` | `C[P@@](CC)C(C)C` | ignores stereo with warning | matches alternative |

Reproduce with `obabel -ismi -ocan` and RDKit
`Chem.MolToSmiles(Chem.MolFromSmiles(text))`.
[Open Babel's parser](https://github.com/openbabel/openbabel/blob/openbabel-3-1-1/src/formats/smilesformat.cpp#L1770-L1786)
specifically places the sulfur lone pair at the root or after the incoming
atom. See also the [non-root controls](main-group-stereo.md). For exchange,
prefer a spelling with an incoming atom and verify the molecular hand.
The case with both a lone pair and H on a secondary phosphine remains
outside the OCL tetrahedral model. Two ordinary neighbours fall below the
threshold in `Canonizer`. D counts as a third, even when plain H is retained
explicitly. No extension to that model is proposed here.

## Three independent observations under local review

The [RDKit arrow extension](https://www.rdkit.org/docs/RDKit_Book.html#dative-bonds)
uses direction explicitly. OCL stores zero-order edges and infers arrow
orientation from the metal endpoint on export. No common acceptor valence
model is assumed.

- **dative-001**. `N.[Cu+]>>N->[Cu+]` is identified as a reaction but
  `parseReaction` reports a third separator. The reversed product spelling
  succeeds. [The last check](../upstream/openchemlib/src/main/java/com/actelion/research/chem/SmilesParser.java#L209)
  counts the arrow after the second separator. The proposal skips these
  arrowheads, preserving rejection of actual extra separators.
- **dative-002**. A metal on the fourth site of phosphorus is explicitly
  present in the SMILES traversal. Moving it one slot and leaving the
  marker unchanged must reverse the hand. The parser uses the real metal
  index, though the zero-order edge is outside OCL's three covalent
  neighbours. Rank the metal last internally while keeping its written
  position. For F, Cl, Br, Pt, all 24 orders and both markers were
  checked against permutation parity. On the pin, 24 of the 48 strings
  are on the wrong side of this division. RDKit 2025.09.3 partitions all
  48 as expected. OCL's displayed descriptors use the order Br, Cl, F,
  virtual site here. This comparison tests geometry, without claiming a
  CIP ranking for an attached metal.
- **dative-003**. `N->[Cu+]` is written as `N.[Cu+]` despite support
  for arrow symbols in [the bond writer](../upstream/openchemlib/src/main/java/com/actelion/research/chem/IsomericSmilesCreator.java#L868).
  Traversal skips every zero-order neighbour. The candidate includes edges
  with exactly one metal endpoint, skips ordinary H, accounts for closure
  numbering and tetrahedral neighbour order, and keeps dative bonds out
  of E/Z reference bonds. Metal–metal and nonmetal–nonmetal zero-order
  bonds still lack a recoverable direction and retain their old output.
  Apply both parser changes first for complete reaction and phosphine
  round trips.

## Evidence

The offline Maven target `-Dtest=DativeStereoTest` and a separate JUnit
replay passed all 15 methods on 8b796f0e. The same observations were
reproduced on 2026.12.2, 4a80692d and a combined local build. On both pin
and snapshot, isolated changes distinguish two, two and four methods,
respectively. All 15 corrected checks passed with all three changes on
each build. Java 8 examples were checked against unchanged and isolated
builds. An additional combined check covered 210 graph and reaction
round trips per build across five metals, seven phosphine traversals,
both markers and three writer modes, plus a mapped N–Cu reaction.

A local comparison used 90 synthetic structures each for Ag, Zn, Pt,
Ni, Cu(I), Cu(II) and Fe, default and explicit H, and five atom and bond
orders. The set included single and repeated donors, chelates, coordinated
imines, isotope labels and phosphines. With the writer alone, 28 of 1,260
starts still encounter the parser's phosphorus ordering issue, including
`F[P@](Cl)(Br)->[Pt]1<-NCCN->1`. With both parser changes all 6,300
reparses recovered the original IDCode. Fourteen starts with bipyridine
gave varying SMILES text. The same variation occurs on free bipyridine
and is being evaluated separately. On all 4,999 [NCI development records](chains.md)
the combined changes left the pin's text, identities and permutation
results unchanged. No accepted data were replaced.
