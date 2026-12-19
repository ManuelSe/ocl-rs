# Reaction file validation

[ReactionFileTest](../validation/java/src/test/java/ReactionFileTest.java) uses
two original, hand-written UTF-8 files. Run `python3 scripts/project.py test-java`
on the pinned 8b796f0e checkout.

| Input | SHA-256 |
|---|---|
| [V2000](../validation/rxn/substitution.rxn) | `76632a6e06e27acf61f1a89c022a0cc96fb92a109412c4627df00500bf0affa1` |
| [V3000](../validation/rxn/substitution.v3.rxn) | `67fdceeeb8a0499e83dff1266438b35cea41130b9724c5935f3f68633a38751e` |

## Independent chemistry

Hydroxide substitutes chloride on carbon-13 methyl chloride to give
carbon-13 methanol and chloride. Each side contains exactly two participants,
one single bond, four implicit H and total charge −1. All values are exact.
The numbers are sparse atom map identifiers, independent of file order.
Each occurs exactly once per side. Reversing participant order on both
sides and atom order within bonded pairs must preserve the reaction.

| Map | Element | Implicit H | Reactant charge | Product charge |
|---|---|---|---|---|
| 3 | Cl | 0 | 0 | −1 |
| 7 | ¹³C | 3 | 0 | 0 |
| 9 | O | 1 | −1 | 0 |

The 7–3 bond is replaced by 7–9. Carbon valence four, neutral chlorine
valence one and the oxygen charge change establish the hydrogen counts.
Mutating just the product oxygen map or reversing the ionic signs must
fail the comparison. This comparison avoids mapping normalization and
the pending `isPerfectlyMapped` discrepancy.

## Protocol

- Parse both inputs from a reader and again from files with UTF-8 BOM
  and CRLF. Write each input to each RXN version. Compare Writer output
  with string output and check the input reaction again for mutation.
- The default parser can decode just the OCL comment header. Check this
  explicitly, then force `ignoreIdCode=true` for every full round trip
  to exercise the actual connection tables. Coordinates are schematic
  and writers rescale them. No absolute coordinate identity is claimed.
- Read two consecutive RD records with different batch values. Check
  Unicode, clearing of absent fields, consuming schema scans, EOF and
  invalid headers. Reject missing RXN or MOL tags, unterminated V2000
  blocks and invalid V3000 count syntax. Check reuse after exceptions.

## rxn-001 · pending review

Truncate the hand-written V3000 file immediately before
`M  V30 BEGIN PRODUCT`. The counts still require two products. Calling
`new RXNFileParser().parse(new Reaction(), cut, true)` returns true
with both reactants and zero products. No OCL shortcut is present.
The [product parser](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/io/RXNFileParser.java#L179-L204)
skips the block at EOF and still returns success. An incomplete record
should be rejected. The semantic control rejects this partial result and
accepts the complete input. A changed result requires review.

Coverage excludes query reactions, catalysts, enhanced stereo groups,
large participant counts, mixed RD entry types and multiline metadata.

A second probe on the pin and upstream 9cb9923f returned success even
at EOF immediately after COUNTS 2 2. The result contained zero molecules.
Both cuts are exercised with each ignoreIdCode setting, with the complete
file checked again after each pair. This finding concerns missing blocks
for declared participants. A zero count is a separate case.
