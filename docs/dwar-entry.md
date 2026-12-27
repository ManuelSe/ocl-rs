# DWAR tables, molecules and master copies

[DwarEntryTest](../validation/java/src/test/java/DwarEntryTest.java) covers the
[DWAR reader](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/io/DWARFileParser.java)
and [creator](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/io/DWARFileCreator.java).
The existing [SD reader controls](sd-reader.md) cover parser selection,
stored FragFp values, descriptor handlers and close state. The checks here
use local strings and temporary files. Run `python3 scripts/project.py test-java`
after registering the new suite.

## Expectations and observations

Start with a literal header, explicit cell boundaries and known payloads.
Check column title sanitization and uniqueness, embedded tabs, CRLF, CR
and LF, non-ASCII characters, empty property values and cleared cells
after each write. Separate public text indices from physical source
indices. A master copy must preserve explanatory text, macros, titles,
column properties and trailing sections while replacing the table.
Check unknown and changed record counts. DataWarrior uses reserved
markers for tabs and newlines. Literal marker escaping remains open.

The coordinate selection matrix crosses all four modes with neither
dimension, either dimension alone and both together. Distinct strings
identify the selected column. Separate molecular tests require a C=O
double bond, opposite tetrahedral assignments with a surviving carbon-13
label, and a 1.23 Å separation along Z. A 0.001 Å absolute tolerance on
that component allows for coordinate quantization. A mapped two-atom
reaction checks the map by element, the change from a single to a double
bond and the separate palladium catalyst. Compare raw IDCodes and
SMILES by decoding the resulting graph. For a stale descriptor version
check the preserved bytes and unavailable fast index separately.

## Proposed changes awaiting review

The tracked `PIN` assertions describe the original build. A separate
copy checks the proposed results. These observations exclude the
already tracked sd-003 close-state issue.

| ID | Test | Observation and proposed change |
| --- | --- | --- |
| dwar-001 | noCoordinates | Index −1 throws despite the documented sentinel. Omit only the coordinate assignment. |
| dwar-002 | plainProperties | Looking up a text column before the first property throws. Return null as for any column without properties. |
| dwar-003 | templateEnd | A second opening tag ends a template. Write the matching closing tag. |
| dwar-004 | noTail | A null line can break writeEnd when copying a table with no footer. Represent no footer as an empty list. |
| dwar-005 | rawProjection | Unknown or inaccurate counts break allocation or duplicate or discard rows. Hidden fields can also cause invalid indexing. Collect actual rows in visible source-column order. |
| dwar-006 | shortRows | Missing trailing fields inherit the last row, including structures. Treat omitted trailing cells as empty when accepting short rows. |
| dwar-007 | wrongPrimary | A reaction named Structure can be reported as an IDCode. Restrict the preferred title to IDCode fields. |
| dwar-008 | readerBom | Reader input rejects a byte order mark accepted through file overloads. Use the existing marker check in both Reader constructors. |
| dwar-009 | invalidFile | Failed header initialization can leak an owned file. Close owned inputs on failure and preserve exception behaviour. |
| dwar-010 | bufferedDetails | Extracted detail bytes disappear from the buffered tail. Capture their encoded lines during combined extraction and buffering. |

The proposed raw table order changes output for consumers that expect
all text before structures. The order is derived from source positions
and the public raw data contract. Binary payload preservation is checked
line by line, independent of platform newline conventions. The file
leak check uses Linux `/proc/self/fd` when available, retrying if garbage
collection intervenes. Reader ownership on failed construction is
unchanged. External DataWarrior rendering, full macro execution,
corrupt binary payload handling and every malformed header are outside
these tests.

## Verification

The 23 tests ran with both expectation sets on pin `8b796f0e`,
release 2026.12.2 and snapshot `4a80692d`. On original, individually
patched and combined builds the original expectations differed by
zero, one and ten named tests. Proposed expectations differed by ten,
nine and zero. Reverse patch order gave identical sources. The 8 prior
SD reader tests passed on the combined pin build.
All ten PR examples matched their stated outputs on each unmodified,
isolated and combined build across the three versions.

An additional local challenge used seed 73 to shuffle two structure
and two text fields with optional auxiliary columns. It varied row
counts and declarations. The original pin differed on 127/128 raw
tables. Separately all 128 master copies with extraction enabled lost
encoded lines from three varying binary payloads. Each isolated change
removed only its own discrepancies and the combined build removed both.
All decoded byte arrays matched the original inputs in every build.

Focused JaCoCo on the original pin covered 144/147 creator lines and
65/66 branches, 336/374 parser lines and 231/286 branches, plus all
eight SpecialField lines. The demonstration main method with a
hard-coded file path was excluded from execution. The branch-local
`python3 scripts/project.py verify` passed with 647 tests and 119 prior
differences before central registration. Rust remains blocked.
