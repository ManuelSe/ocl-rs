# MOL2 import, export and file wrappers

[Mol2EntryTest](../validation/java/src/test/java/Mol2EntryTest.java)
exercises
[Mol2FileParser](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/io/Mol2FileParser.java)
and inherited
[AbstractParser](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/io/AbstractParser.java)
entry points. Run `python3 scripts/project.py test-java` after registering
the suite. The inputs are synthetic. No external structures are needed.

## Independent expectations

The [Tripos MOL2 format guide](https://zhanggroup.org/DockRMSD/mol2.pdf)
describes section indicators, atom and bond records, comments and blank
lines. The tests use sparse atom IDs, reversed endpoints and reordered
hydrogens. Preserve the source names, partial charges, substructure ID
and substructure name. Java stores the latter two as the atom chain ID
and amino field. Check that all atoms are flagged as ligand atoms.

Test a carbonyl double bond, neutral benzene with six aromatic atoms
and three formal double bonds, a saturated ring, and ammonium with
four explicit H atoms and formal charge +1 on N. The tests also record
Java's valence-based negative charge for a singly bonded oxygen without
explicit hydrogen. This last observation does not establish how a
missing hydrogen should be interpreted. Java treats amide bonds as
single and discards un, nc and du records. Unknown numeric bond orders
are rejected. The twelve charge labels are tested separately from
partial-charge storage and formal-charge assignment.

OCL negates Y and Z on input and leaves X unchanged. Check the raw text
and the first read after saving, since a second round trip can cancel
a sign error. Chosen coordinates in Å use at most four decimal places
and are directly compared after decimal parsing. The locale check
locks and restores the format locale. A separate child JVM with an
ASCII default checks the effects of file encoding. Read its files
again in the UTF-8 parent. Only Linux descriptor checks require
`/proc/self/fd`, with fresh paths if collection intervenes.

## Pending differences

Tracked `PIN` assertions capture observations. A separate copy checks
proposed corrections. Each change is scoped to one identifying test.

| ID | Test | Observation and proposal |
| --- | --- | --- |
| mol2-001 | axes | Y and Z change signs on reopening. Undo the Java conversion when writing. |
| mol2-002 | locale | Localized decimals break coordinate parsing or lose partial charges. Use per-save formatters with locale-independent symbols. |
| mol2-003 | fullWidth | Adjacent values can join at full field widths. Preserve a minimum separator in the AbstractParser padding helpers. |
| mol2-004 | helperState | Missing or stale ring information loses aromatic labels or throws. When needed, compute ring helpers on a copy and map atom indices through hydrogen reordering. |
| mol2-005 | ranges | Selecting a positive start can dereference a missing molecule. Count headers, skip whole records, clear serial mappings and handle empty input. |
| mol2-006 | comments | A blank atom line or comment can be parsed as data. Skip blanks and full-line comments inside atom and bond sections. |
| abstractparser-001 | zip | No ZIP entry is opened on either path. Read the first regular entry and write one named entry per archive. |
| abstractparser-002 | encoding | A non-UTF-8 default can lose names. Use UTF-8 consistently for plain and gzip paths. |
| abstractparser-003 | badGzip | Invalid gzip input leaves an open file. Close the owned input if gzip initialization fails. |

The original APIs do not specify both range endpoints. Retain the
existing successful zero-based, exclusive upper bound and negative
sentinels. Check 36 endpoint combinations, multi-record loads and an
unresolved serial that matches only a previous molecule. With no ZIP
entry open, the underlying parser sees empty input. That can throw
on the pin or return no result when only the empty-input fix is used.
The independent ZIP output assertion requires the archive itself to
contain the expected entry. The proposed name strips the outer ZIP
extension. Older plain files in a different charset still require an
explicitly configured reader. Changes to the protected padding
helpers can add whitespace for full-width fields. MOL2 is the only
in-tree subclass.

Remaining gaps include complete SYBYL atom typing, nonstandard
headers, other substructure records, ambiguous missing hydrogens and
archive selection when several regular entries are present. No
general claim about lossless MOL2 interchange follows from this suite.

## Evidence

The 17 tests ran twice on the pin and with both expectation sets on
pin `8b796f0e`, release 2026.12.2 and snapshot `4a80692d`. Original
expectations differed in zero, one and nine named tests for unchanged,
individual and combined builds. Corrected expectations differed in
nine, eight and zero. An initial reverse-order application hit shared
patch context around the coordinate lines. Narrowing the context
without changing either fix made both orders produce identical sources.

An additional seed-81 challenge shuffled all twelve atoms of explicit-H
benzene 200 times, alternating fresh and neighbor-only helper states.
The original writer failed every case. With mol2-004 alone or with all
nine changes, all cases preserved six aromatic labels, atom order,
names, charges and the original helper state. Focused JaCoCo covered
173/186 Mol2FileParser lines and 98/128 branches, plus 99/107
AbstractParser lines and 59/80 branches.

All nine Java examples were checked against unmodified, isolated and
combined builds on all three versions. The first project verification
rejected a charset check whose upstream calls occurred only in a child
JVM. After adding direct parent readback and repeating the matrix,
`python3 scripts/project.py verify` passed with 670 branch-local tests
and 119 prior differences before central registration. Rust stays blocked.
