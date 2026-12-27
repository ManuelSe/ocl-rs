# Carbon isotope priorities in external RXN files

[ReactionFileIsotopeTest](../validation/java/src/test/java/ReactionFileIsotopeTest.java)
uses original, synthetic 2-propanol records. The labels distinguish two
otherwise identical methyl groups. Retention and inversion are file
fixtures without any claim about a reaction mechanism. The complementary
[RDfile panel](rd-isotopes.md) concerns H/D/T substitution.

## Record design

The source is V3000 text with a blank comment. The independent basis is
Accelrys *CTfile Formats*, December 2011, [Conventions, p. 10](https://www.wincept.eu/toxlab/pdf/ctfile.pdf#page=10),
[CTAB grammar and identifiers, pp. 12–17](https://www.wincept.eu/toxlab/pdf/ctfile.pdf#page=12)
and [V3000 rxnfile, pp. 43–44](https://www.wincept.eu/toxlab/pdf/ctfile.pdf#page=43).
Both whitespace and literal case may vary after the fixed record prefix.
Atom and bond identifiers are unique within their respective blocks.
File order, CTAB identifiers and atom maps are independent.

| Atom | CTAB ID | Map | x | y | Implicit H |
| --- | ---: | ---: | ---: | ---: | ---: |
| Secondary C | 91 | 17 | 0 | 0 | 1 |
| O | 4 | 3 | 0 | 2 | 1 |
| Left methyl | 27 | 45 | −2 | −1 | 3 |
| Right methyl | 15 | 19 | 2 | −1 | 3 |

With O on a solid wedge and H away, O, left methyl and right methyl
run counterclockwise. Carbon-13 on the left gives S. Swapping the two
masses reverses the CIP assignment without changing the index parity.
A hashed wedge reverses both. Raw parity accounts for the permutation
of the three explicit neighbours after each read. Equal carbon labels
(12, 13 or natural on both sides) remove the stereocentre despite the
distinct atom maps. An intentionally wrong mass assignment and an
intentionally inverted hand must each fail the unchanged checks.

The 24 atom orders, six bond orders, four pairs of wedge directions and
two isotope placements give 1,152 input reactions. The product uses the
complementary permutation. Tests check all atoms, charge, H counts,
bond orders, mapping, mass, absolute group and stereo. Additional checks
cover continued property names, BOM and CRLF, UTF-8 names, both RXN
writers, embedded codes and table-only reads. Editing only one wedge
in an exported table discriminates the code and table paths.

## Review items

| Draft | Observation and scope |
| --- | --- |
| rxn-003 | The four file overloads leave descriptors open on success and rejection. Close the owned stream on exit. Preserve caller readers, including the following sentinel. On Linux the check uses the temporary file's target in `/proc/self/fd` and retries a baseline sample if garbage collection intervenes. Elsewhere only the parsing and caller ownership checks run. |
| rxn-004 | Extra spaces between counts throw. Some role or CTAB boundaries lose products on the pin and raise a missing-role exception after rxn-001. Normalize only RXN control lines and the CTAB terminator. Invalid counts and a damaged fixed prefix remain invalid. |
| rxn-005 | The writer localizes V3000 participant counts in Arabic and Persian formatting locales. Java reads them back, masking the difference. C-locale `sscanf` with `%d %d` after the fixed prefix converted zero fields for the Arabic original and both fields for the proposal. An exploratory Open Babel 3.1.1 import converted neither the English nor Arabic V3000 file, so it supplied no differential evidence. |
| molfile-004 | Mixed-case MASS and CFG lose isotope and wedge information. Normalize only the atom and bond property names with the root locale. Chlorine retains its mixed-case element symbol. This does not address every CTAB keyword. |
| rxn-006 | A complete role block with an invalid bond type produces a partial participant even though the molecule read returns false. Reject that participant before adding it, preserving earlier successful ones. This also rejects unsupported tables for which the molecule reader returns false. Embedded-code reads can still bypass the tables. |

The last case corrupts each side of each file version, checks the
molecule parser separately and retries with a valid record. It covers
a distinct condition from [missing role blocks](reaction-files.md).
With rxn-006 alone, a missed CTAB terminator can cause the concatenated
tables to be rejected earlier. This interaction is asserted separately
from the successful read required with rxn-004.

## Verification

Run `python3 scripts/project.py test-java` after registration. The focused
pin run with JaCoCo 0.8.13 entered 13/13 methods, 117/117 lines and 61/70
branches of RXNFileParser. The committed tests preserve the observed
behaviour. Proposed expectations and patches remain separate for review.

The pin 8b796f0e, 2026.12.2 (fca222ea) and snapshot 4a80692d were checked
with assertions enabled. The eleven tests ran with both expectation sets
against unchanged code, five isolated patches and all five together.
All 42 runs produced the predicted failure sets. Five Java 8 examples
were each run on unchanged, isolated and combined code on all three
builds (45 runs). Reverse patch order produced identical sources.
An additional check combined molfile-003 with these changes on each build
and checked the existing merged179 integration separately. All four ran
26 tests covering the new panel, allene, tetrahedral and alkene records,
file routes and recovery. No general support for additional agent roles,
arbitrary malformed files or full CTfile grammar is inferred.
