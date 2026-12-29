# Selecting and saving MOL2 records

The six [MOL2 cases](mol2-entry.md) interact when selected records are
saved. In particular, changing the Y sign alone can turn a previously
readable field into a parse error. Keep the sign and separator changes
together. A combined reader and writer change also covers the helper
state of entries returned by the reader.

## Test and controls

[Mol2CoordinateSweep](../validation/differential/Mol2CoordinateSweep.java)
checks all triples of zero and both signs of 999.9999, 1000, 9999.9999
and 10000 Å. These are synthetic boundary values. Their frequency says
nothing about the prevalence of large coordinates in real molecules.
OCL inverts Y and Z on input, so the nine-field output must contain
X, −Y, −Z and a partial charge of −0.125. Check the first readback,
the original molecule and the text separately. Each value fits exactly
at the requested decimal precision. Five controls remove a separator,
reverse either sign, introduce a decimal comma or flip the charge.

With a JDK 21 compiler, set `OCL_CP` to the class path under test.
For an overlay put the compiled classes before the unchanged jar.
Use a fresh JVM for each run.

```sh
build=$(mktemp -d)
javac -proc:none -cp "$OCL_CP" -d "$build" validation/differential/Mol2CoordinateSweep.java
java -cp "$build:$OCL_CP" Mol2CoordinateSweep observe
java -cp "$build:$OCL_CP" Mol2CoordinateSweep
```

The first invocation records failure counts. The second requires all
checks to pass and was also run on the unchanged parent as a negative
control. It stopped on an unreadable row.

## Direct coordinates

The three original draft groups on parent 4a80692d were A for axes
and locale (5aff0551), B for separators and ring helpers (a3fbf06f)
and C for range selection and comments (9ee6fd29). Each cell counts
rejected rows and then changed molecules among successful reads.
Each locale has 729 trials. C had no effect on these counts.

| Writer | US | France |
| --- | ---: | ---: |
| Unchanged | 504 / 216 | 729 / 0 |
| A | 504 / 0 | 504 / 0 |
| B | 0 / 720 | 729 / 0 |
| A + B | 0 / 0 | 0 / 0 |

The identical totals of 504 hide a change in which rows fail.
In the US run the unchanged writer leaves a separator before Y and Z
for 225 triples. Adding A causes 144 of these 225 to fail. For instance,
when X is 1.5 and Y is 1234.5678, the parent reads Y as −1234.5678.
With A, the text contains `1.5000-1234.5678`. With A and B this becomes
`1.5000 -1234.5678` and the original Y is recovered. The explicit
separator is needed when the sign takes the tenth character.

## Read, select, save, reopen

Use all six nonempty contiguous ranges of three distinct records with
and without an atom-section comment. These 12 selections cover 20
individual records with internal Y of 1234.5678. Check names and order,
individual atom fields and unchanged helper status during save. Counts
in later columns only include records that reached that stage.

| Groups | Selections rejected | Save exceptions | Reload exceptions | Changed on reload |
| --- | ---: | ---: | ---: | ---: |
| None | 9 | 5 | 0 | 1 |
| A | 9 | 5 | 1 | 0 |
| B | 9 | 0 | 0 | 6 |
| C | 0 | 8 | 0 | 12 |
| A + B | 9 | 0 | 0 | 0 |
| A + C | 0 | 8 | 12 | 0 |
| B + C | 0 | 0 | 0 | 20 |
| A + B + C | 0 | 0 | 0 | 0 |

The two runs on pin 8b796f0e agreed with each other and with the runs
on release 2026.12.2 and the parent.
The three-way source merges in both orders matched the two parser
files in pooled revision 3dea57a1 byte for byte. Both orders, that
revision and aggregate tree e13b0b8c passed the strict probe. No new
pinned exception is required.

The 17 Mol2EntryTest methods ran with both recorded and corrected
expectations on 12 builds, including each subset, both complete
merge orders, the pin, release and aggregate. Each added group
changed exactly its two named results. The three archive and encoding
checks still needed the separate AbstractParser changes. All 17 corrected
checks passed on the aggregate. The existing range interpretation
and coordinate conventions still warrant maintainer review. Third-party
subclasses of AbstractParser may also observe extra padding.
