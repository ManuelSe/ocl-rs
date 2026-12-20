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

**pdb-003 · cysteineTemplate / templateControl.** Cysteine is registered
as Cys. Lookup lowercases its key, so CYS, Cys and cys all return null.
All other 19 standard codes resolve and an unknown code returns null.
Geometry fallback leaves Cys–Gly and Gly–Cys–Gly without the single
bond from the cysteine carbonyl to the next nitrogen at 1.33 Å.

Changing only the key exposed a second problem. The template refers to
sulfur as SC instead of SG. In a pair of cysteines, both sulfurs and
the disulfide disappeared. The comparison now supplies SG and OXT labels
without changing the template topology. For internal cysteine, no OXT
is present to delete. The comparison permits coupling at a same-chain
backbone C with only CA and a double-bonded oxygen attached, subject to
the existing C–N distance test.

The two-cysteine control checks sulfur serials, coordinates and bonds.
At 2.03 Å the 14 atoms have 13 bonds including a single S–S bond. At
3 and 6 Å only the 12 intra-residue bonds remain. Other controls cover
Gly–Cys, chain changes, TER breaks and the OG position in serine.
The pdb-001 comparison preserves nonterminal glycine coupling. When a
terminal glycine has no OXT record, the existing duplicate O placeholder
and serial persist. The combined comparison below removes the placeholder.

**pdb-004 · ligandOnly / ligandInput.** Both PDBFileParser and ModelParser
accept an initial HETATM. StructureAssembler describes ligand grouping
by connectivity without requiring a protein. Its caller PDBFileEntry
checks for a missing protein before assigning a name. Despite this,
extractMols throws NoSuchElementException on an empty protein fragment
reduction. The comparison skips protein building for an empty residue
map. Tests cover methanol with and without water, both extraction
overloads, water alone and a protein-containing control.

**pdb-005 · noOxtCompatibility / glycinePair.** With only N, CA, C and O
and an explicit TER, glycine has four input records. Both createResidue
and full extraction produce five atoms, four bonds and two copies of
serial 4. The createResidue contract ties atoms to supplied records and
takes bonds from the template. Only one carbonyl oxygen is supplied.
The same duplication occurs across all 19 templates reachable on the pin.

The combined comparison for pdb-001, pdb-003 and pdb-005 matches the
single-bonded backbone oxygen only to OXT. It permits direct peptide
coupling at an open backbone carbonyl instead of relying on deletion of
the duplicate. At a C–N spacing of 1.33 Å between distinct chains without
TER, the original coupling also spans the chain change, with or without
OXT. This is a boundary probe using an omitted separator. The comparison
checks chain identity on both coupling paths. With TER, the break is
respected on both builds even if the chain ID is reused.

The mapping checks use independently specified side-chain names and
synthetic coordinate tags. They exercise the 19 reachable templates
before correction and all 20 after correction with OXT present and
absent. Each no-OXT residue is then paired with glycine. The atom
count, C–N single bond and C=O double bond are checked. These probes
do not establish side-chain geometry or stereochemistry.

## Evidence and limits

On pin 8b796f0e and clean snapshot 2d39ecf3, all 18 project methods
passed with no skips, explicitly reproducing five discrepancies.
The expanded comparison requiring correct outcomes passed 13 methods
on each unmodified JAR, 16 with the combined template and peptide change
and 18 when pdb-002 and pdb-004 were also applied. The two independent
remaining failures after the combined change were partialAlternate and
ligandOnly. JUnit Platform was used with the changed classes compiled
separately ahead of each JAR. Snapshot SHA-256 was
`a7e5a3e6b892b1958384072eb8ee9dacaa92b258d3f3a56c124f1a079c7ece73`.

Multi-model ensembles, covalent ligand detachment, real coordinate corpora
and placement energies remain open.
