# Ligand selection followed by search and extraction

[SelectionContacts](../validation/differential/SelectionContacts.java)
tests sequences of public calls on
[StructureCalculator](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/flexophore/calculator/StructureCalculator.java)
and [Molecule3D](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Molecule3D.java).
These sequences exercise application use. No internal caller was found
that requires this particular ordering. No resource or reference change
is needed.

## Inputs and expectations

An amine chain has one terminal nitrogen and six carbons. The receptor
is formaldehyde. One ordinary hydrogen per component is explicit and
initially flagged for its own component. The seven heavy atoms satisfy
the [multi-component size rule](structure-partition.md). The receptor
pair does not. After `markLigands`, `makeProteinRigid` should remove the
receptor hydrogen only. Sites are tracked by atom map, name, element,
partial charge and unrelated flags. The partial charges are identity
markers. The geometry is synthetic and tests the implemented contact
heuristic, without inferring an affinity or physical conformation.

- A nitrogen followed by a carbon wildcard matches exactly the first
  two sites. The nitrogen has only one explicit neighbour.
- The donor and acceptor bond directions make 120°. The 3.2 Å case
  is inside the [distance window](structure-calculator.md) and the
  4 Å control is outside it.
- The singular ligand copy should retain eight sites including the
  marked hydrogen. Both component listings should give just the seven
  heavy sites. Every retained bond is checked by mapped endpoint pair
  and order, with either a double or a triple between sites 3 and 4
  in zero-based order.
- Each bond variant crosses 110 ordered placements of the hydrogens,
  two heavy-component orders, cold, neighbour and CIP starts, two
  search orders and two distances. This gives 2,640 sequences per
  variant. Neighbours are explicitly prepared before each search
  and extraction. The source order is compared immediately across
  each search, after any helper reordering. An exploratory run that
  reused stale neighbours after singular extraction was discarded.

## Why the changes belong together

All 16 subsets of the following changes were compiled over 4a80692d.
Both application orders of the complete set produced identical Java
sources.

| Key | Head | Scope |
| --- | --- | --- |
| S | f31bc42a | Movable matches, clear and typed atom transfer |
| P | 59a64cc2 | Flag assignment and receptor hydrogen removal |
| F | 97a9bc8f | Component extraction, ligand copy and crop |
| H | a0dce504 | Hydrogen contact indices |

**A newly missed contact.** With P and F, 990 of 1,320 expected
contacts were missed. With S added, all 1,320 were missed. Previously
the fragment search sometimes sorted the ligand to the front. Once
that search preserved order, the late sort in `getHBonds` invalidated
the indices of the grid and donor table. Adding H restores every
contact and preserves every negative. The same effect occurs with
only four heavy atoms. Use the receptor-first geometry of
`StructureGeometryTest` at 3.2 Å and 120°. Search for a single
movable nitrogen, prepare neighbours again and count hydrogen
contacts. On the unchanged parent the counts are 1 and 1, with S
alone 1 and 0, and with S and H 1 and 1.

**Other ordering effects.** With S, F and H but without P, 880 initial
flag checks and 1,760 checks after hydrogen deletion failed. With S,
P and H but without F, the singular extraction changed input order
and failed its output check on all 2,640 double-bond sequences.
The complete set passed that panel.

**Dependency on [PR 292](https://github.com/Actelion/openchemlib/pull/292).**
Without S, plural `extractLigands` overflows in `clear`. The probe
records the first such overflow and skips further plural calls only,
retaining the failure. With S the older [bond type issue](component-extraction.md)
becomes reachable. With all four changes, all 2,640 triple-bond
sequences failed in plural extraction alone. For a seven-carbon
chain flagged LIGAND with a triple between atoms 2 and 3, the stored
order is read as zero after extraction. With a82ac634 added, it is
three. Both panels then pass. Keep the combined selection change
on hold pending that correction and a fresh check on the merged base.
No additional upstream bug is counted.

## Reproduction and controls

Set CP to the selected JAR, optionally preceded by the compiled overlay
classes. Use JDK 21 and fresh processes. Add `observe` for historical
counts without the final failure assertion.

```sh
out=$(mktemp -d)
javac -proc:none -cp "$CP" -d "$out" validation/differential/SelectionContacts.java
java -ea -Xmx160m -cp "$out:$CP" SelectionContacts
java -ea -Xmx160m -cp "$out:$CP" SelectionContacts triple
```

The pin 8b796f0e, 2026.12.2 and 4a80692d gave the same counts per
variant. The combined review tree 84514cff passed both panels.
The strict triple run rejected both the parent and the four-change
overlay without PR 292.

The 34 existing tests in StructureGeometryTest, StructurePartitionTest,
StructureMovableMatchTest, StructureSelectionTest, ComponentExtractionTest,
Molecule3dClearTest, Molecule3dTransferTest and Molecule3dOrderTest
passed their characterizations twice on the pin and once on each
comparison build. With corrected expectations the four-change overlay
failed only copiedBonds and explicitWater. The former passed after
adding PR 292 and the latter after also adding
[PR 310](https://github.com/Actelion/openchemlib/pull/310) at 1af17385.
Water removal is independent of this sequence. The combined review
tree passed all 34 corrected checks. No test was skipped.
