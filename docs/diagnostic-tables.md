# Conformer diagnostic tables

[DiagnosticTableTest](../validation/java/src/test/java/DiagnosticTableTest.java)
runs systematic generation on butane, pentane and hexane with seed
123. Each internal bond admits three indices. With one choice per
rigid fragment the attempt counts are 3, 9 and 27. The all-conformer
rows are checked against the diagnostic entries including unsuccessful
attempts. The permutation table must agree on the number attempted.

For hexane, check elimination-rule indices against decimal row numbers
0 through 26, bond frequencies against the public rotor data and
fragment widths against the seven header fields. The pin writes
character values instead of decimal numbers. Index 0 becomes NUL,
9 becomes a tab and 10 a line feed. The outer frequency values 9
introduce two extra tabs in the bond table. A final tab produces an
empty eighth field in the fragment export.

The local S1-A conformergen-007 proposal addresses all three exports.
The first elimination row contained NUL at position 177 in the
standalone parent example. The corrected row contains no NUL and
the widths of the first three example rows are 4, 6 and 7 instead
of 4, 8 and 8. Stored names, including the frequency column spelling,
are retained. The 27 numbers were also read with DWARFileParser.
Reading the bare table initially returned no rows. The parser requires
a file-info block. Only the read-back control adds this wrapper.
The writer's original text is checked independently. Run the panel
via `python3 scripts/project.py test-java`.
