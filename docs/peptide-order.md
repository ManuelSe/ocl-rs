# Peptide links at insertion codes

[PR 354](https://github.com/Actelion/openchemlib/pull/354) was opened on December 31.

## pdb-021

Protein [PDB ATOM records](https://www.wwpdb.org/documentation/file-format-content/format33/sect9.html)
run from the amino to the carboxyl terminus. The insertion letter
distinguishes residues sharing a number. Alphabetical sorting can
change their order. In mmCIF the [author identifier](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_atom_site.auth_seq_id.html)
can differ from the sequential label.

On the [3PTB files](crystal-pose.md), the 223 amino acids appear
in PDB record order and in the same order by mmCIF sequence labels
1 through 223. All 222 adjacent carbonyl carbon to nitrogen distances
are between 1.27685 and 1.37713 Å, below the library cutoff of 1.8 Å.
At three sites the lettered residue comes first.

| Author identifiers in sequence | mmCIF labels of middle two |
|---|---|
| 183, 184A, 184, 185 | 164, 165 |
| 187, 188A, 188, 189 | 169, 170 |
| 220, 221A, 221, 222 | 198, 199 |

StructureAssembler moves the unlettered residue ahead of the lettered
one. All three original adjacencies per site are lost. The [test](../validation/java/src/test/java/PdbSequenceTest.java)
uses two glycines 1.33 Å apart at the peptide contact. Read their
serial IDs after CIP preparation and require a single bond.

## Isolation

The [independent checker](../scripts/sequence_panel.py) identifies
atoms by element and exact source position after reversing the PDB
frame rotation. It compares the peptide links to the deposited
sequence. The ordering error is distinct from the [cysteine and OXT
issues](pdb-audit.md). A link out of Cys220 belongs to both sets.
The union on the pin therefore contains 20 missing links.

| Build | Missing links per assembly | Synthetic failures of 336 |
|---|---:|---:|
| Pin | 20 | 72 |
| Pin with order only | 12 | 0 |
| Parent 4a80692d9 and master 46b34fc3 | 9 | 72 |
| Isolated e5c20099a | 0 | 0 |
| Combined ee6733c6 | 9 | 72 |
| Combined b00f31fb | 0 | 0 |

Each result holds for the default and all four combinations of the
two boolean extraction options in each format. Comparing the current
parent to the isolated change, and the two combined versions, all atom
tuples agree as multisets. All existing bonds remain and only the nine
predicted single bonds are added. The water and ligand counts agree
within each pair. On the historical pin the order change removes eight
duplicate oxygen sites during coupling. Twelve cysteine exits remain
unlinked. An independent agent reproduced the missing-link counts on
the pin and prior combined build by serial, with and without the water
option. That check used a temporary serial-order comparison. This is
not a release sign-off.

## Scope and controls

For residues with the same chain and author number compare sequence
labels, then the lowest atom serial. PDB repeats the author number in
the label field. Regular serial order is assumed in this fallback.
Keep the original ordering for distinct author numbers. Arbitrary
renumbering, missing labels and multiple models remain outside scope.

The [panel](../validation/differential/SequencePanel.java) varies
four author numbers and twelve ordered pairs of distinct insertion
codes. Each has three PDB settings (close, distant and TER), two
mmCIF settings (close and distant) and two more with atom IDs reversed
in mmCIF. Each build was run with assertions on and off. The
[reports](../reports/peptide-order.json) retain both the comparison
counts and the trace hashes. The 80 pre-existing PDB and mmCIF tests
returned the same outcomes within each before/after pair. Their
pinned expectations passed in 80, 75 and 52 cases on the pin,
PR parent and combined build respectively. Other proposed changes
deliberately depart from the pin.

For each jar in OCL compile the panel together with the test. Include
JUnit Platform standalone in JUNIT. Use a separate output folder per
build for classes and a common folder for traces. Use the build keys
from the report. The pinfix variant applies only the StructureAssembler
ordering hunk to a disposable copy of the pin.

```sh
javac -proc:none -d "$classes" -cp "$OCL:$JUNIT" \
  validation/java/src/test/java/PdbSequenceTest.java validation/differential/SequencePanel.java
for mode in ea da
do
  java "-$mode" -cp "$classes:$OCL:$JUNIT" SequencePanel \
    "$pdb" "$cif" "$traces/$key-$mode.txt"
done
python3 scripts/sequence_panel.py "$pdb" "$cif" "$traces" >"$traces/summary.json"
cmp "$traces/summary.json" reports/peptide-order.json
```
