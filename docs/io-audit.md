# MOL query and label preservation

[IoAuditTest](../validation/java/src/test/java/IoAuditTest.java) compares
query semantics, atom identifiers and text with exact equality. The six
methods passed twice on pin 8b796f0e and once on clean upstream 9cb9923f
with no skips. Three tests intentionally reproduce failures. A change in any
failure requires review. All three remain pending independent assessment.

Run `python3 scripts/project.py test-java` after integrating the inventory.
For a comparison build use the same Maven project with
`-Dtest=IoAuditTest -Docl.jar=/absolute/path/to/candidate.jar test`.
The comparison JAR SHA-256 was
`f7ee077f46f31777583820544e8f0d2fa6c534a94f3c71b0eb14b87528d59017`.
All inputs are synthetic. Query writers receive initialized CIP helpers,
coordinate scaling disabled and zero-based atom indices. The parser uses
defaults and CIP helpers are requested again before checking the result.

## io-001 · hydrogen threshold and map loss

A carbon query excluding 0, 1 and 2 hydrogens requires at least three.
A methyl group in ethane satisfies this condition. Neither carbon of
ethene does. In hydrogenControl, the two-hydrogen minimum round-trips,
and changing only that field to 4 in V2000 or HCOUNT=3 in V3000 restores
the three-hydrogen minimum and the predicted search results. Atom map 17
survives in both controls.

In threeHydrogenLoss, MolfileCreator and MolfileV3Creator omit this
representable query combination. Both readers report no H constraint.
The V2000 row is also three characters short. Map 17 moves from columns
61–63 to 58–60 and reads back as zero. V3000 retains the map.

## io-002 · V3000 atom list truncation

An inclusive list of 17 valid elements ends with bromine and iodine.
The source query matches iodine and its V3000 text includes all 17 symbols.
In atomListTruncation, reading succeeds but iodine disappears from the
list and no longer matches. In listControl, either Br or I survives in
position 16 and only the included element matches. The single atom line
fits within 80 characters. MolfileParser.interpretV3AtomList uses a
16-entry array and stops consuming elements at that limit.

## io-003 · V3000 data group attached to the wrong atom

The hand-written methanol example uses the OCL custom label field.
Carbon carries map 17 and oxygen map 42. In labelControl, identifiers 1
and 2 follow row order. In labelRemapping, they are exchanged and all
references, including the bond and DAT ATOMS list, are updated. The label
should remain on carbon. Bond endpoints and maps survive but oxygen gets
the label. MolfileParser.interpretV3SgroupLine subtracts one from the file
identifier. The bond reader resolves identifiers through getUsedAtomIndex.
The scope is OCL custom labels on permuted atom IDs. Third-party support
for this extension and handling of arbitrary data groups remain untested.
