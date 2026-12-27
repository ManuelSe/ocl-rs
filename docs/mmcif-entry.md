# mmCIF entries and connections

`MmcifEntryTest` exercises local parsing into PDBFileEntry. The 15 tests
use synthetic strings, rows and temporary files. The Java pin supplies
observations only. Separate assertions describe proposed corrections.
No coordinates or metadata were downloaded.

## Independent checks

Under [CIF 1.1 syntax](https://www.iucr.org/what-we-do/digital-standards/cif/cif1/file-syntax)
a comment after the data heading is optional. Data names and reserved
words are case-insensitive. Values preserve case. Test both quotes
with an interior matching character followed by a letter, tabs, blank
lines, an inline comment and semicolon text with indentation, an
embedded hash and line breaks. Compare LF and CRLF input. Verify
wrapped rows, partial-row errors and the cursor after skipping a table.

The [insertion code](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_atom_site.pdbx_PDB_ins_code.html)
distinguishes residues with the same author number. Interleave two
copies of a synthetic C–O component with insertion codes A and B.
Their serial pairs must be {2,4} and {3,5} even after reversing rows.
For testing template edges in isolation use a deliberately stretched
2.4 Å pair. Without a template there should be no geometric bond.
Check negative, zero and positive residue numbers. Separately verify
that an explicit covalent link can join residues in either order.

Reverse the column order and check carbon or oxygen identity, atom
serial, alternate and insertion labels, chain and author identifiers,
occupancy, and all three signed Cartesian coordinates in Å as written.
Malformed numeric coordinates must fail. The dictionary entries for
[occupancy](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_atom_site.occupancy.html)
and [isotropic B](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_atom_site.B_iso_or_equiv.html)
distinguish an occupancy default of one from an unavailable B value.

## Pending differences

The tracked `PIN` branch records current behaviour. A separate test
copy with `PIN` false checks the proposals.

| ID | Test | Observation and proposed change |
| --- | --- | --- |
| mmcif-001 | templateIdentity | Zero and negative numbers can miss bonds. Distinct insertion codes can be joined. Start the sorted search before the first actual candidate and include the insertion code in sorting and matching. |
| mmcif-002 | firstItem | The line after the data heading is discarded. Let the normal dispatch read it. |
| mmcif-003 | missingDate | A status block without a deposition date passes null to the formatter. Leave the date unset and continue parsing. |
| mmcif-004 | tokens | Text lines are trimmed and concatenated. Preserve multiline text, scan quoted values and whitespace correctly, recognize EOF and update the end state when skipping. |
| mmcif-005 | nameCase | Uppercase names lose IDs and atom tables. Match names case-insensitively while preserving values and original header strings. |
| mmcif-006 | optionalColumns | Absent fields can index a row at −1. Use a dot for missing insertion code, one for occupancy and NaN for unavailable B. Map unknown sequence markers to zero as in atomDescription. |
| mmcif-007 | ownedFile | File inputs remain open. Close owned streams after success or error, leaving caller-supplied readers open. |

The descriptor check uses Linux `/proc/self/fd` where available. It
retries on fresh files if a collection could have closed a leaked
descriptor. Plain and gzip data checks run independently of that
facility. The network entry point was excluded.

These changes retain OCL's section delimiters outside text fields
and one header name per line. Full CIF grammar, alternate-site and
model selection, insertion codes in explicit link identifiers and
external archive correspondence remain open. Tokenizing skipped
tables adds work and can expose malformed quoted fields. The choice
of NaN for an absent B value needs review. The public atom checks
establish successful parsing and preservation of accessible fields.

## Evidence

Checked pin `8b796f0e`, release 2026.12.2 and snapshot `4a80692d`.
The original expectations differed in zero, one and seven named tests
on unmodified, individually patched and combined builds. The proposed
expectations differed in seven, six and zero. Reversing patch order
gave identical sources. All seven Java examples were checked before,
individually and together on all three versions.

A separate challenge used seed 66 and 100 shuffles of serials 2–19
for nine pairs covering author numbers −1, 0 and 1 with insertion
codes ?, A and B. Each shuffle lost at least one expected pair on
the pin. All nine pairs were recovered on every shuffle with
mmcif-001 alone and with all seven patches.

Focused JaCoCo on the original pin covered 144/148 MMCIFParser lines,
39/39 MMCIFTable, 19/19 MMCIFBlock and 45/45 MMCIFElement lines.
All 51 existing PDB tests passed on the pin with the combined changes.
After adding a retry for collection during descriptor inspection,
the previous review index was rejected as stale. Regenerating the
local candidate changed only the test digest and scope digest.
`python3 scripts/project.py verify` passed with 624 branch-local
tests and 119 previous differences before central registration.
Rust remains blocked.
