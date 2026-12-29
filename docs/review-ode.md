# ODE review through named imports and descriptor generation

[ReviewOde](../validation/differential/ReviewOde.java) extends the
[record checks](ode-records.md) for **ode-group-001**. Retain S3-A and
the pooled change. A valid primary structure can be silently replaced
by another compound while both the result count and the number of
missing structures look correct. This is follow-up evidence from the
original contributor. Independent scientific approval remains open.

## File and API coverage

DWARFileCreator writes native table content. Each test saves a private
temporary file with the older DataWarrior extension `.ode`. This selects
ODEFileParser in CompoundFileHelper.readChemObjectsFromFile. The normal
`.dwar` route and CompoundFileParser's general factory select a separate
reader. No inference is made about the prevalence of these older files.

| Lot | Sample | Reference |
| --- | --- | --- |
| A | S-lactate | Chloromethane |
| B | Acetonitrile | Bromoethane |
| C | Absent | Chloromethane |
| D | R-lactate, no coordinates or fingerprint | Bromoethane, no coordinates or fingerprint |
| E | Carbon-13 labelled dimethyl ether | Absent |
| F | Absent | Absent |
| G | S-lactate | Bromoethane |

Each primary role has five structures and two gaps. The expected lot
sequence is ABDEG for Sample and ABCDG for Reference. Check both
directions by exchanging the physical structure columns. Declare
the second structure's child columns before those of the first. For
each physical layout reverse the column property blocks separately.
Add a single-structure control. For each of these five layouts compare
full-width rows with a copy omitting only trailing tabs. The latter is
a policy check for short rows already accepted by the reader. In these
copies D lacks its trailing cells and F contains only its lot. No extra
fields, invalid structures or truncated headers were introduced.

Each of ten files is checked four ways.

1. Read with next() only.
2. Read with the legacy moreRecordsAvailable() only.
3. Alternate the two methods starting with next().
4. Use the public helper to read IDCodes, IDCodes with coordinates and
   names, and named structures. Select Lot without a GUI. Require all
   three imports to agree on counts and retained row identities.

For direct reads compare the two text columns, each row's raw structure,
coordinates and stored FragFp, and the molecule and recomputed FragFp.
The three direct traversals require Lot and Comment as the only text
fields. The helper chooses Lot by name and is insensitive to extra
fields. Encoded coordinates and fingerprint values are compared to
their source entries. This tests association, without claiming independent
validation of the descriptor algorithm. The single-column transition
A to B explicitly requires distinct computed fingerprints. The opposite
lactate configurations have distinct IDs. At the stereocentre, priorities
are hydroxyl, carboxylate, methyl and hydrogen. The written neighbour
order gives S for @ and R for @@. Check those assignments, the single
negative oxygen, isotope, elemental composition and bond orders in
addition to IDCode equality.

## Observed failures and interactions

On full-width writer output with Sample first, the parent helper retains
ABCDG. Reference is being imported. Reversing property declarations
restores the correct lot sequence while still exposing chemical columns
as text in direct reads. A single-column file with trailing tabs omitted
gives ABDEFG because F inherits E's structure. In a full-width
single-column file the legacy transition from A to B changes the stored
fields but the molecule and computed fingerprint are stale. Some short
rows also cause the original library to print coordinate decode errors
when retained coordinates are combined with a different IDCode.

| Build | Full width / 20 | Omitted tails / 20 | Total / 40 |
| --- | ---: | ---: | ---: |
| Pin 8b796f0e twice and parent 4a80692d | 4 | 0 | 4 |
| Row repair 79d8dfa8 alone | 6 | 6 | 12 |
| Column repair ea394d8e alone | 10 | 0 | 10 |
| Group ae300d9e | 20 | 20 | 40 |
| Integrated a58766ba | 20 | 20 | 40 |

A passing pair requires all its row checks to pass. These totals count
file and reader combinations, not independent bugs. Both repairs are
required. No pooled or integrated regression appeared. The main
compatibility risks remain the changed text-field indices and custom
subclasses depending on which advancement method calls the other.

## Reproduction

Use JDK 21 and set OCL to a local classpath. For an isolated run compile
ODEFileParser from the indicated revision with `javac --release 8`
against the parent JAR and prepend the class output directory. The probe
writes one TSV line per pairing and exits nonzero after reporting all
mismatches. Letters on direct checks denote input rows. In a helper
failure, `lots-` shows the actual selection and lettered checks refer
to expected entries in the ordered result.

```sh
out=$(mktemp -d)
javac -proc:none -cp "$OCL" -d "$out" validation/differential/ReviewOde.java
rc=0
java -ea -Xmx128m -XX:ActiveProcessorCount=2 -Djava.awt.headless=true \
  -cp "$out:$OCL" ReviewOde > "$out/ode.tsv" || rc=$?
sha256sum "$out/ode.tsv"
echo "exit $rc"
```

Both pin runs matched the parent TSV with SHA-256
`17dc88c39f6c3084b37c6ab24d071eecba13decc8e0db7be0b1bc12e7b5af7af`.
The group and integration matched with
`69e116c4535fad967f588d9fa01b0bde7b7b679a7a5f01a268472a2f09b879a9`.
No cases were skipped.
