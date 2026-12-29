# PDB and mmCIF metadata through the shared entry API

[EntryMetadata](../validation/regression/EntryMetadata.java) checks two
proposed review pools against the same synthetic point and independent
metadata. It complements the [PDB entry](pdb-entry.md) and
[mmCIF entry](mmcif-entry.md) tests. All inputs are in-memory strings.

**Keep the two mmCIF changes together.** Restoring the first item can
turn a previously successful read into an exception if the status block
has no date. The optional-field change resolves that regression. The
three PDB changes are additive and can be reviewed together. The absent
map change also applies to entries read from mmCIF. It is sufficient to
include it once. Retain the individual confidence assessments. The choice
of return value for an absent section is less certain than a lost field.

| Mask bit | Review head | Revision |
| --- | --- | --- |
| 1 | pdb-group-013 | 91acda13b |
| 2 | pdb-group-015 | baecacb43 |
| 4 | pdb-017 | ac68d26a2 |
| 8 | mmcif-group-002 | e13495603 |
| 16 | mmcif-group-003 | 3dbb84219 |

All five heads share parent 4a80692d9. Three-way merging the overlapping
parser files against that parent gave identical source in either order.
The two formats modify separate files. The PDBFileEntry changes were
also tested independently of both parsers.

## PDB mixed sections and matrices

The same parser reads 24 combinations of all six orders of three matrix
triplets, with or without a caveat, with or without name and formula
records. A minimal entry is read after each to check for stale state.
Two distinct DBREF1/DBREF2 pairs surround an ordinary DBREF. The
extended rows must retain their tags and order. The ordinary record
must preserve its payload and must still work by itself.

The matrix serials are 7, 21 and 105. All contain an explicit final flag.
Read each row from its public list and verify that the serial matches the
position of the triplet in the file. Use the parsed coefficients to
transform (2, −3, 5) in the file coordinate system. The expected outputs
are derived geometrically.

| Transformation | Expected point |
| --- | --- |
| Identity | (2, −3, 5) |
| Quarter turn about Z, then add (8, −3, 2) | (11, −1, 7) |
| Half turn about Y, then add (−4, 6, 0.5) | (−6, 3, −4.5) |

[ModelParser](../upstream/openchemlib/src/main/java/com/actelion/research/chem/io/pdb/parser/ModelParser.java#L111-L114)
intentionally reverses the Y and Z signs for PDB. The probe verifies
(2, 3, −5) in the atom record and reverses the signs before applying the
raw MTRIX text. In the mmCIF fixture all three coordinates remain as
written. The matrix application is a consumer-side check. No OCL routine
applying these MTRIX getters was found.

The unchanged parent lost the caveat routing in 12/24, mixed database
references in 24/24 and earlier matrix triplets in 24/24. The English
17-APR-24 header lost its date and ID in all French runs and none of the
English runs. Bits 1 and 2 together fixed all of these observations. Dates
were compared to local midnight. Each locale ran in its own JVM.

Without bit 4, missing map lookups and formatting failed on all 24 PDB
entries and on an independent mmCIF entry. With that change, absent keys
return null and ID lists are empty. Present names and formulas, independent
list edits, explicit remark updates, sorting and formatting were checked.
Ordinary REMARK text parsing remains disabled upstream.

## mmCIF dispatch and missing values

Cross two heading layouts, two case and text layouts, complete or sparse
atom columns and a status block with or without a date. Each result is
checked for case-preserved entry ID, title, date, one atom with the correct
identity, coordinates, insertion marker, sequence and occupancy, plus a
keyword **after** the table. The folded layout includes a multiline title.
Category separators are retained. This panel makes no claim of full CIF
grammar support.

| Changes | Correct entries out of 16 | Exceptions | Other mismatches |
| --- | ---: | ---: | ---: |
| Neither | 2 | 13 | 1 |
| First item, tokens and case only | 4 | 12 | 0 |
| Optional fields only | 6 | 8 | 2 |
| Both | 16 | 0 | 0 |

Aggregate improvement hides one newly failing case with the dispatch
changes alone. In the following input the parent skips the status line.
With bit 8 alone that line reaches a date parse with a null argument.
With both bits the date remains absent, and the ID survives.

```text
data_X
_pdbx_database_status.status_code REL
#
_entry.id AbCd
#
```

An omitted occupancy column defaults to one. Explicit zero survives.
Malformed numeric coordinates and occupancy are still rejected.
Explicit `?` or `.` tokens in occupancy or B columns continue to throw
NumberFormatException on every build. These are different from omitted
columns and from a sequence marker. The desired interpretation of an
explicitly unknown occupancy needs separate review. AtomRecord exposes
no public B-value getter, so omission is tested by completing the read
and checking the other columns.

## Replay

Compile with Java 21. Put the selected overlay first on the runtime
classpath. Use 0 for the unchanged parent, 7 for the PDB pool only,
24 for the mmCIF pool only, or 31 for both. Omit the numeric argument
to survey a new build.

```sh
javac -cp "$PIN" -d "$OUT" validation/regression/EntryMetadata.java
for lang in en fr
do
  java -ea -Duser.language="$lang" -Duser.country=FR -cp "$OUT:$CP" EntryMetadata "$MASK"
done
```

All 32 combinations, pin 8b796f0e, release fca222ead and integrated tree
ba82b2077 matched the expected observations in both locales (70 runs).
All checks passed with both pools and on the integrated tree. Separately,
25 existing metadata tests passed on each of pin, parent, both pools and
the integrated tree, with corrected expectations on the latter two.
No archive downloads or external records were used.
