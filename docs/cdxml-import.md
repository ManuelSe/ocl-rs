# CDX and CDXML import

[CdxImportTest](../validation/java/src/test/java/CdxImportTest.java) exercises the
Java CDXParser entry points using hand-written XML and independent little-endian
binary records. No ChemDraw installation, external drawings or OCL writer output
are required. The pin assertions record Java behaviour. The alternative assertions
describe candidate corrections pending review.

## Independent checks

- The binary fixture specifies element (0x0402), [isotope](https://chemapps.stolaf.edu/iupac/cdx/sdk/properties/Atom_Isotope.htm)
  (0x0420), [charge](https://chemapps.stolaf.edu/iupac/cdx/sdk/properties/Atom_Charge.htm)
  (0x0421), y then x in 16.16 fixed point (0x0200), endpoints (0x0604/05),
  order (0x0600) and [display](https://chemapps.stolaf.edu/iupac/cdx/sdk/properties/Bond_Display.htm)
  (0x0601). Direct charge, mass, bond type, atom count and coordinate
  assertions complement comparisons to separately specified SMILES. Those
  comparisons share OCL canonicalization and alone cannot prove field fidelity.
- The drawing of bromochlorofluoromethane places F above the centre, Cl lower
  left and Br lower right. With F toward the viewer and implicit H behind,
  F → Cl → Br runs counterclockwise. The expected SMILES is `F[C@H](Cl)Br`.
  Reversing endpoints and switching Begin to End preserves this result.
  Hashing the wedge gives the opposite enantiomer.
- An embedded OMe group with one external connection gives dimethyl ether.
  Repeating the bracketed unit in `F–[13CH2]–O–Cl` one through four times
  preserves both terminal halogens and one carbon-13 per repeat.
- The pin centres a horizontal carbon–oxygen pair at ±0.725 after translation
  or uniform scaling (absolute tolerance 1e-12). This is a drawing convention.
  Distances are checked before canonicalization because computing an IDCode
  can itself separate coincident atoms. Null and empty byte arrays are rejected.

## Observations and proposed corrections

| Draft | Pinned observation | Candidate check |
| --- | --- | --- |
| cdx-005 | A second string parse inherits both atoms from the first drawing. | Reset document state on each parse. Reused IDs, disjoint IDs and deliberate appends are distinguished. |
| cdx-006 | Coordinate cleaning is lost on byte input. | Pass the option to the child parser for binary CDX and UTF-8 XML. |
| cdx-007 | Solid and dashed bonds disappear. Bold doubles become singles. | Read the stated order for supported displays, including solid triples. |
| cdx-008 | Wavy bonds carry type −1. An adjacent carbonyl can become single. | Use a crossed double or undirected single. Limit adjacent stereo cleanup to wedges. |
| cdx-009 | A hollow wedge and its attached fluorine disappear. | Map the narrow end to the first atom of an up bond in either orientation. This approximates hollow styling. |
| cdx-010 | Repeated whitespace produces NaN. | Tokenize trimmed runs of whitespace. |
| cdx-011 | Fluoride or hydroxide is discarded from its sodium salt. | Keep isolated valid charged atoms. Retain the neutral stray carbon filter and sodium chloride control. |
| cdx-012 | An omitted [node position](https://chemapps.stolaf.edu/iupac/cdx/sdk/properties/2DPosition.htm) triggers a null dereference. | Lay out the imported graph separately using supplied points as anchors when possible. Check seven incomplete ethanol drawings, marker cleanup, a populated target and an unspecified alkene. |
| cdx-013 | Turkish and Azerbaijani case conversion loses Isotope. | Normalize XML names with Locale.ROOT and restore all test locale defaults. |
| cdx-014 | Negative one becomes 255 or −16777216. | Read the signed byte or the signed high byte in the legacy ChemDraw 8.0 four-byte representation. Check −1, 0 and +1 in each. |

Candidate layout does not promise absolute page placement or restoration of
missing stereochemical geometry. Wavy single bonds retain connectivity without
asserting a particular configuration. The JavaScript DOM path, drawing fidelity
and general CDX support outside the selected fields were not validated.

## Verification

The pin (8b796f0e), release 2026.12.2 (fca222ea) and snapshot 4a80692d were
checked with assertions enabled. Eighteen tests were run with both expectation
sets on unchanged code, ten isolated changes and all ten together. Each isolated
change reversed only its own discrepancy. All 72 runs matched the predicted
failure sets. Reverse patch order yielded identical Java source. Each of ten
standalone Java examples was compiled for Java 8 and run before its fix, with
that fix alone and with all ten together (90 runs). Combining these changes
with cdx-004 passed all 18 corrected tests and three bond order controls on
each build. Focused JaCoCo 0.8.13 coverage on the unchanged pin reached
58/65 lines and 31/35 branches in CDXParser, 269/308 lines and 151/213 branches
in CDXMLParser and 129/311 lines in CDX2CDXML, excluding nested classes.
