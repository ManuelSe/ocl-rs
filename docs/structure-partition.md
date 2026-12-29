# Ligand selection and protein rigidity

[StructurePartitionTest](../validation/java/src/test/java/StructurePartitionTest.java)
checks ten public entry points of
[StructureCalculator](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/descriptor/flexophore/calculator/StructureCalculator.java).
Synthetic positions use Å. Site names, atom maps, isotope, partial charges,
coordinates and retained bonds identify atoms before and after mutation.
No active external calls to the two flag setters were found in the pinned
OCL tree. The size rule is an implementation heuristic. It does not
establish which component would bind a protein.

## structurecalc-011 · Flag assignment

`ligandFirst` and `partitionFlags` use a receptor O–H and a carbon-13
ligand C–H. The control puts the ligand hydrogen first among the two
hydrogens. When the receptor hydrogen comes first, its deletion moves the
ligand hydrogen into the deleted slot. The pin sets RIGID at the vacated
index despite having explicitly skipped the ligand. This occurs with
unprepared, neighbour, ring and CIP helpers. The correction only sets the
flag on retained receptor atoms. Repeating the operation leaves the
surviving ligand unchanged. The existing removal criterion for receptor
atoms of atomic number at most one was left as found.

`componentLimits` checks `markLigands` with one component and with a
second, two-carbon component. A single component qualifies even outside
the multi-component limits. With several components, check sizes 1, 6,
7, 8, 89, 90 and 91 against the inclusive 7 to 90 rule. Two eligible
chains must both be selected. Previous ligand and rigid flags are replaced
while unrelated flags survive.

On a freshly built graph, `partitionFlags` finds neither the seven-atom
ligand nor the two-atom receptor marked. After an edit that joins the two
chains, an earlier classification can also survive. The proposed change
prepares missing neighbours on a copy, inverts the hydrogen reordering
map and assigns only the selected flags at their original indices. Existing
helper tables are reused when valid. Plain hydrogens are excluded from the
component count as before. This path allocates an additional copy when
helpers are missing. Unlike the deletion error, this finding depends on
whether the caller is expected to prepare neighbours before marking. The
public method does not specify that prerequisite.

## Inactive methods

The following methods contain commented algorithms and constant returns
dating back to 20db9392. Their return values and unchanged inputs are
observations only. No replacement scientific algorithm is proposed.

| Check | Pinned observations | Independent controls |
| --- | --- | --- |
| inactiveTraversal | Both `dfs` overloads return −1 and leave the supplied visited set unchanged, including depths 0, 1, 3 and 99 and both ring options. | Six-membered ring, separate two-carbon chain, two components and seven bonds. |
| inactiveLigandSelectors | `markLigand(m)` returns true without setting flags. The numbered overload returns −1 for indices 0 to 2. | No, one or two eligible components under the active plural selector. |
| inactiveNeighborhood | `cropLigand` and `getInterMolecularInteractions` return null. `addHydrogensAroundLigand` returns false. `makeProteinFlexible` returns −1 with or without a center and with both backbone options. | Separate carbons at 2.9, 3.25 and 4 Å, radii 1 and 5 Å. The middle separation lies inside the commented contact interval for two 1.77 Å carbon radii. The active hydrogen method adds four H atoms only to the movable carbon. |

These observations do not establish a lack of interactions or successful
ligand assignment. See [rotation](structure-rotation.md) and
[selection](structure-selection.md) for separate active callers and fixes.

## Verification

Use JUnit standalone with the chosen OCL JAR and `-c StructurePartitionTest`.
Tracked assertions characterize the pin. A separate copy with `PIN = false`
challenges the same inputs with the intended flags. The draft example was
compiled for Java 8 and run on each configuration.

| Build | Characterization | Challenge | Example output |
| --- | --- | --- | --- |
| Pin 8b796f0e | 6/6 twice | 5/6 | true false false |
| PR base 4a80692d | 6/6 | 5/6 | true false false |
| Combined a2e01b91 | 6/6 | 5/6 | true false false |
| Base plus proposal | — | 6/6 | false true true |
| Combined plus proposal | — | 6/6 | false true true |

Only `partitionFlags` failed before the correction. A separate sweep
permuted all four sites at each helper level and placed two hydrogens in
all 55 pairs of slots among nine carbons. One hydrogen was bonded to each
chain. All three unchanged builds misassigned 48 of 96 rigidity cases and
missed all 55 fresh selections. Both corrected builds passed all 151 cases.
With previous proposals included, the partition, geometry, paths, rotation,
selection and component extraction classes passed all 37 corrected tests,
with none skipped.
