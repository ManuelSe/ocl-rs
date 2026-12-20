# PDB coordinate and residue assembly audit

[PdbAuditTest](../validation/java/src/test/java/PdbAuditTest.java)
builds its own small fixed-column records using the
[wwPDB 3.3 coordinate conventions](https://www.wwpdb.org/documentation/file-format-content/format33/sect9.html).
The examples are synthetic fragments, with no external structure data.
Run `python3 scripts/project.py test-java` after inventory integration.
Comparisons are exact. Coordinates in Å are parsed from decimal strings and
copied, with Y and Z negated in OCL. Serial numbers identify the atoms
across assembly and template reordering. Occupancies are dimensionless.

## Positive and negative controls

- Replacing LF with CRLF preserves the records. The PDB atom name CA
  occurs both for an alpha carbon and a calcium ion. Element columns
  77–78 distinguish them. Check serial 99999, residue 9999, insertion
  code, chain, occupancy and coordinate signs. A nonnumeric coordinate
  must fail.
- Two consecutive glycine residues have ten free amino acid heavy
  atoms before condensation and nine in glycylglycine. The assembled
  chain must contain eight bonds including a single peptide bond and a
  double bond from the first carbonyl carbon to oxygen. No internal
  OXT is provided. The C–N spacing in this example is 1.33 Å.
- Separate glycine, methanol and distant water are extracted as three
  groups. Reciprocal CONECT entries describe a single C–O bond. Both
  default extraction and extraction with water reassignment disabled
  preserve that decomposition. No separate inference of the CONECT
  contribution is made because geometry also supports the bond.
- A methanol with alternate oxygen positions has one common carbon and
  occupancies 0.75 and 0.25 on oxygen. The raw records and all-positions
  build retain all three entries. A named first location remains selected
  if that location is also supplied for carbon.

## Pending discrepancies

**pdb-001 · terminalOxygen / backboneControl.** The raw GLY records contain
both O and OXT. The two oxygen atoms of the amino acid template share
the name O. In both direct residue construction and full extraction,
serial 4 and its coordinates are assigned twice. OXT at serial 5 should
supply the single-bonded oxygen. The comparison change uses OXT only when
present, preserving the existing internal peptide coupling path.

**pdb-002 · partialAlternate / alternateControl.** In the ligand geometry
path, Residue uses the first location ID as a filter, including a blank.
With a shared carbon first, both oxygen positions disappear. With an
alternate oxygen first, the shared carbon disappears. The intended
selection retains the shared atom and the first named location. The
comparison also exercises dot and question-mark placeholders via
AtomRecord. No occupancy maximization, other alternate-selection policy
or full mmCIF compliance is implied.

**pdb-003 · cysteineTemplate / templateControl.** Cysteine is present
in the template array but registered as Cys. Lookup lowercases its key.
CYS, Cys and cys therefore all return null. All other 19 standard codes
resolve and an unknown code returns null. With the key corrected, the
template has seven heavy atoms including one sulfur. Downstream effects
on disulfide handling require further review.

## Evidence and limits

On pin 8b796f0e and clean snapshot 2d39ecf3, the ten methods passed with
no skips, explicitly reproducing the three discrepancies. A separate
local copy required correct outcomes. It passed seven methods on each
unmodified JAR, eight with each individual fix and ten with all three.
Only the corresponding regression changed for each individual fix.
The comparison used JUnit Platform with the changed classes compiled
separately ahead of each JAR. Snapshot SHA-256 was
`a7e5a3e6b892b1958384072eb8ee9dacaa92b258d3f3a56c124f1a079c7ece73`.

A separate exploratory probe with only the methanol HETATM and CONECT
records read both atoms but raised NoSuchElementException during
extractMols on both builds. StructureAssembler.buildProtein reduces an
empty residue list. The intended contract for files without a protein
needs separate investigation. Multi-model ensembles, covalent ligand
detachment, real coordinate corpora and placement energies remain open.
