# PDB groups, connectivity and hydrogen placement

[PdbAssemblyTest](../validation/java/src/test/java/PdbAssemblyTest.java)
extends the [coordinate and residue audit](pdb-audit.md) with 14 tests.
The inputs are synthetic fixed-column records. A separate ATOM record
is included in the ligand cases so the pin does not encounter pdb-004.
Run `python3 scripts/project.py test-java` after inventory integration.

The main path is PDBFileParser → PDBFileEntry.extractMols →
[StructureAssembler](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/io/pdb/parser/StructureAssembler.java).
Direct assembly also checks reversed record order, null nonstandard
connections and an explicit nonstandard link. Atom serials identify
sites. Coordinate arguments to the test builder are in the OCL frame in
Å. The writer reverses the Y and Z signs for PDB. Comparisons of counts,
bonds, formal charges and flags are exact.

## Observations and proposed corrections

The seven differences below are pending review. The tracked `PIN`
expectations retain the unmodified Java observations. An isolated copy
with `PIN` false checks the proposed outcomes.

### pdb-006 · secondPosition

The methylamine fragment has two implicit H on nitrogen. The N–Zn
direction at (0.701, 1.714, −0.990) is within 0.001 radians of the
second position and outside the π/5 cutoff for the first. Java checks
only the first position and keeps both H. The suggested change checks
every position and applies the existing charge rule once for that bond.
This leaves one H. The first-position and clear-direction controls
give charges −1 and 0 respectively. A distant zinc stays separate.

This is a consistency check on the existing collision rule. The formal
charge of a real coordination complex cannot be inferred from this
example. The change leaves charge selection, multi-metal behaviour and
the orientation of any remaining H to the existing algorithms. In
particular a charge adjustment alone need not move a first-position H.

### pdb-007 · metalSerial

A 2.1 Å ligand O–Zn pair forms one zero-order bond with Zn listed
first. Reversing the serial order splits it into two molecules even
with reciprocal CONECT. The merge loop checks the same endpoint twice.
The comparison selects the metal endpoint explicitly. A distant metal,
protein metal handling, reversed input records and both detachment
settings serve as controls.

### pdb-008 · waterFirst

A water oxygen reassigned to the zinc group is still treated as the
start of a solvent residue if it has the lower serial. The solvent path
skips bond construction. The comparison uses the assigned group key
and preserves the original atom metadata. Both orders then give one
ligand containing a zero-order bond. A water 6 Å away stays solvent.

### pdb-009 · recordedBridge

A reciprocal CONECT pair links carbon atoms in distinct ATOM and HETATM
residues 1.5 Å apart. The two atoms appear in the joined result with
zero bonds and four implicit H each. Giving the same pair as a
nonstandard connection yields the intended single bond and three H
each. The comparison restores recorded non-metal links involving
HETATM across residue boundaries when ligands are joined. It reuses
the distance and duplicate filters and skips pairs already represented
by detachment markers. No bond is inferred between the same two groups
in the absence of an explicit link.

### pdb-010 · detachedReuse

When detached, the two fragments each carry one `LNK` atom at the
midpoint. Joined extraction on the same entry subsequently returns
four atoms instead of the two obtained on a fresh entry. The comparison
restores the original bridge references after detached extraction.
A second detached view still contains one marker on each side.

A supplemental glycine N–methyl probe checked the same combination.
With both changes, joined extraction before and after detachment
produced one N–C bond and one and three implicit H on those atoms.
With pdb-009 alone the existing stale markers remain after detachment
but no extra N–C bond is added on top of the two marked links.
The pin's separate terminal oxygen discrepancy is unchanged.

### pdb-011 · lowAngles

The [earlier in-line comparison](https://github.com/Actelion/openchemlib/commit/f0d35ab7)
took the absolute deviation from 111° and required it to be less than
15°. After extraction into WaterInteractionHelper only the angle
itself is inside the absolute value. The public helper accepts even
zero. Its native caller supplies nonnegative angles in radians.
Restoring the former comparison rejects two 90° pairs in an example
with one further 120° pair, leaving the water in solvent. A triad with
all three angles near 120° still qualifies. N, O and S distance controls
straddle the existing strict windows.

### pdb-012 · unqualifiedNeighbor

A candidate water at the origin has two neighbouring ATOM oxygens.
The third direction points to a water with no qualifying ATOM
neighbours. All three angles are near 120°. The candidate is promoted
because its own serial is found in the candidate set on each pass of
the neighbour loop. Looking up the neighbour instead leaves both
waters in solvent. A pair of mutually supporting candidates and a
three-neighbour site still qualify. Disabling reassignment leaves
the waters in the solvent group.

## Evidence

The 14 tests were run with assertions enabled on pin `8b796f0e`,
release 2026.12.2 and snapshot `4a80692d`. The original expectation
branch differed in zero, one and seven tests on original, separately
changed and combined classes. The corrected branch differed in seven,
six and zero. Both patch orders gave identical sources. The seven Java
examples were checked on all three versions before, after their
individual changes and with all seven changes.

All 24 paired runs with the [hydrogen assembly](hydrogen-assembly.md)
changes individually or together retained the expected results for
the corresponding original or corrected PDB branch. The 18 prior
PdbAuditTest cases also passed with both sets of changes on the pin.
Focused JaCoCo measured 299/318 lines and 220/266 branches for
StructureAssembler and 10/11 lines and 12/12 branches for
WaterInteractionHelper. Full mmCIF, real coordinate ensembles,
experimental metal speciation and binding energies remain outside
these checks.

The branch-local inventory integration passed
`python3 scripts/project.py verify` with 590 tests and 119 previously
registered differences before central registration of these findings.
Rust remains blocked.
