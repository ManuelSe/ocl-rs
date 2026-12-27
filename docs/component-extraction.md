# 3D component and atom selection

[ComponentExtractionTest](../validation/java/src/test/java/ComponentExtractionTest.java)
covers five headless cases for
[StructureCalculator](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/flexophore/calculator/StructureCalculator.java).
The fixtures use explicit elements, coordinates and bond tables.
Run `python3 scripts/project.py test-java` after registration. The
committed expectations record Java observations with `PIN` enabled.
The candidate tests preserve the independent controls.

## structurecalc-009 · Component size and identity

The public `extractFragments` documentation promises all connected
components with more than five atoms. Its implementation returns null
for every input. The loop has been commented out since the method was
introduced at 20db9392. No call site, deprecation notice or subsequent
implementation was found in the pinned or current Java sources.

The proposed implementation prepares neighbour helpers and uses the
existing `getConnexComponents` convention. Atoms counted by `getAtoms()`
participate, including labelled hydrogen isotopes. Plain hydrogens are
excluded and order-zero coordination contacts do not join components.
As with other helper preparation, ordinary hydrogens can move to the
end of the source table. The selection is copied with
`copyMoleculeByAtoms`, retaining the source query mode and stored bond
types. It does not depend on resetting a used destination.

For non-null input an empty list means there were no qualifying
components. Callers checking only for null need an emptiness check
in this case. A null argument still returns null.

- `components` checks the group numbers, first indices and membership
  of interleaved components of sizes 5, 6 and 7. The first two carry
  the ligand flag and the seven-membered ring is rigid. Explicit
  methane contributes just one vertex. Empty ligand input gives an
  empty list.
- `componentExtraction` checks sizes 0 through 8 and the threshold with
  a five-carbon chain carrying H, D or T. For the interleaved example
  only the six-site nitrile and the ring qualify. Their atomic numbers,
  maps, nitrogen-15 label, partial charges, atom names, flags, coordinates,
  triple bond and ring closure are checked for cold, neighbour-ready and
  CIP-ready sources. Changing the returned coordinates must leave the
  source and a repeated extraction unchanged.
- A separate six-site structure has I above, Br left, Cl below and a
  fluoromethyl group to the right. In priority order the three halogens
  run counterclockwise. With the lower-priority carbon toward the viewer
  the assignment is R. Reversing the wedge gives S. Both assignments
  and the corresponding wedge are checked after a spectator is removed.
  A disconnected alkoxide query checks charge and a non-ring restriction.

## structurecalc-010 · Remapping selected bonds

The two `extractFragment` overloads share an implementation.
`copyAtoms` appends a selection without clearing the destination.
Both code paths supplied numeric bond orders to a method expecting
encoded types. For a triple bond the order is 3 and the type is 4.
The stored value 3 is decoded as order zero. Selecting a wedge also
loses its type, and the neighbour loop puts the later-selected atom
first. The candidate uses `copyBond` with the original endpoint roles
mapped to the new indices. Zero ESR offsets are consistent with the
atom copy convention. Combining unrelated pre-existing stereo groups
is outside this check.

- `inducedSubsets` checks all 32 subsets of a cyclopentene in forward
  and reverse order through all three entry points. Two sites in the
  five-cycle are adjacent when their index difference is 1 or 4.
  Only the 2–3 edge is double. All other edges are single. Nonadjacent
  pairs must remain unbonded.
- `append` checks a nonempty destination, a disconnected selection,
  duplicate indices and an empty selection. Only the first occurrence
  of an index is appended. Existing atoms and bonds are preserved.
- `copiedBonds` checks seven types in both orders, with and without a
  destination offset, including foreground highlights. A separate query
  carries a bond restriction and an OR group to check metadata transport.
  No chemical claim about a stereogenic axis is made for the metadata
  fixture. The bond-table copy retains a Zn–N coordination contact.
  Neighbour-based extraction continues to exclude that zero-order link.

## Isolation and verification

The [Molecule3D findings](molecule3d.md) affect the callers.
A fresh destination subclass asserts that both tables are empty on
entry to `clear()` and bypasses the known recursion for this one call.
It is never reused. The tests of `copyAtoms` use ordinary destinations.
Nonempty `extractLigands` creates its own destination and hits the
recursive clear. A separate JVM with a 512 KiB stack reproduced that
failure on all three unmodified versions before and after these changes.
The proposed changes do not fix or hide the earlier clear, atom-transfer
or PPP metadata issues.

The pin 8b796f0e, release 2026.12.2 (fca222ea), snapshot 4a80692d and
cumulative merged204 build were tested. Both expectation sets were run
against each parent, the isolated proposals and both combined. All
32 runs gave the predicted failure sets. Each change affected only its
designated method. Reverse application produced identical sources.
All 24 standalone example executions matched their tables. The new
panel, Molecule3dClearTest and StructureSelectionTest passed 13/13 on
each combined build with the appropriate earlier expectations.

With the earlier clear and atom-transfer changes in merged204, the two
extraction overloads reused an ordinary destination and the append path
used a fresh one. For each enantiomer, all 720 selection orders were
checked for each path. All 4,320 results retained the maps, site
identities, roles of the wedge endpoints and expected configuration.
In a mixture with a seven-site rigid component and a five-site ligand,
`extractLigands` returned just the six-site ligand.

Focused JaCoCo 0.8.13 checks reached all lines and branches of the two
grouping overloads, component listing, both subset overloads and
`copyAtoms`. The one-line stub and all 15 lines and eight branches of
its proposed implementation were entered. The regular suite reached
four of eight `extractLigands` lines and one of six branches. Nonempty
ligand behaviour was checked separately as described above.
