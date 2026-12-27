# Diastereotopic atom IDs and hydrogen representation

[DiastereotopicAtomTest](../validation/java/src/test/java/DiastereotopicAtomTest.java)
checks the public surface of
[DiastereotopicAtomID](../upstream/openchemlib/src/main/java/com/actelion/research/chem/contrib/DiastereotopicAtomID.java)
and both hydrogen expansion methods of
[HydrogenHandler](../upstream/openchemlib/src/main/java/com/actelion/research/chem/contrib/HydrogenHandler.java).
All molecules are synthetic. SMILES layout uses seed 42.

## Replacement as an independent control

The [IUPAC definition of enantiotopic sites](https://goldbook.iupac.org/terms/view/E02083)
uses replacement to identify mirror products. Replacement at
[diastereotopic sites](https://goldbook.iupac.org/terms/view/D01685)
gives diastereomers. OCL puts the atom stereocentres of each marked copy
in a common AND group. Thus mirror products and identical products should
give the same ID, whereas diastereomeric products should be distinguished.
The test compares the entire predicted equivalence relation, without
assigning any particular IDCode to a group.

- The hydrogens on methane, ethane and ethene yield equivalent products.
  Replacing one of the two methylene H atoms in ethanol gives one of a
  mirror pair. They remain equivalent for this API.
- At a fixed configuration of 2-butanol, replacing one methylene H creates
  a new stereocentre while retaining the existing configuration. The two
  products are diastereomers. Both starting hands are tested.
- Marking a terminal H on propene gives distinct E and Z products.
  Toluene has distinct ortho, meta and para carbon environments.
- The two methyl carbons in isopropanol are grouped. In valine, marking
  one methyl gives a second stereocentre next to the fixed alpha centre.
  The groups are distinguished. The invented wedge can select different
  sites when H is expanded, so the methyl ID pair is compared unordered.
  Exact IDs are compared at the other six heavy atoms.

## Caller-visible changes

`getAtomIds` calls `addMissingChirality` on the supplied molecule. The
default added centres belong to AND group zero. The overload also accepts
OR and ABS. An existing stereo bond is retained on repeat. This operation
can add wedges to prochiral sites and assign a previously unspecified
stereocentre. Use a copy when the original drawing must be retained.
The diagnostic `test` returns indexed lines. `markDiastereotopicAtoms`
prints diagnostic lines and writes first-occurrence group numbers as
custom labels. Its output is captured under a JUnit resource lock. The
empty graph gives an empty array. No null contract is inferred.

## diastereo-001 under local review

Read `CC([H])C([H])C` with `MODE_MAKE_HYDROGEN_EXPLICIT`. Each middle
carbon of butane has one explicit H and one implicit H. Replacing one
of these H atoms produces labelled butane at position 2 or the equivalent
position 3. End reversal and mirror equivalence predict one H group.
Instead the pin gives two IDs and a wedge on just one of the two carbons.
Swapping the two H bonds exchanges which carbon receives the wedge.
The failure survives neighbour, ring, parity, CIP and full helper requests.

The trial molecule has one atom temporarily changed to X. When this
atom was an ordinary H, helper preparation can move it and its bond
out of the hydrogen tail. A fresh molecule can also have interleaved
H atoms. The proposal captures the
[atom and bond maps](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedMolecule.java#L3849)
on the trial molecule before preparing helpers. Hydrogen handling uses
disjoint swaps, so each map is its own inverse. The preferred bond,
its source endpoint and the ESR atom can then be edited by source index.

The test rebuilds all 720 atom orders, each with a deterministic bond
order cycling through 120 possibilities. Atom maps identify the original
sites. Before correction, 264 inputs split the two sites and 288 lacked
the expected two wedge-bearing carbons. Both counts became zero. In the
asymmetric control `CC([H])C([H])F` the pin put two wedges on one carbon
and none on the other. The corrected result is one each.

[Issue 80](https://github.com/Actelion/openchemlib/issues/80) illustrates
the compatibility concern for stored NMR assignments. The earlier repair
to the X atom label is retained. In a separate pin comparison of 20
small structures with implicit and fully expanded H, all 40 arrays of
IDs and stereo-bond endpoint lists were unchanged. Saved assignments
for affected sites may need recalculation. These checks do not cover
fragment conversion, general 3D stereochemistry or existing X labels.

## diastereo-002 under local review

The active `getNumberOfHydrogens` method adds the count of plain hydrogens
at each heavy atom, then counts each hydrogen vertex. The source comment
already notes the possible duplication.
[Plain hydrogen count](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedMolecule.java#L376)
includes explicit ordinary H. Methane gives 4, 5 or 8 depending on whether
zero, one or four H atoms are drawn. Adding only implicit H at heavy atoms
restores 4 in all three cases. Every hydrogen vertex, including D, T,
molecular hydrogen and hydride, is still counted once. The tests cover
partial and full expansion, mixed isotopes and charged salts.

## Verification

The offline Maven target `-Dtest=DiastereotopicAtomTest` passed 11 methods
on 8b796f0e. Direct JUnit replay passed. All original observations matched
on 2026.12.2, 4a80692d and the local combined build. On the pin and
snapshot, the corrections distinguish three and two methods respectively
in isolation. With both applied the 11 corrected checks passed on all
four builds. The Java 8 examples reproduced the split and double count
on the unchanged versions and the expected results with the isolated
changes. No accepted observations were edited.
