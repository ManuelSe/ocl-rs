# Atom maps after fragment hydrogen handling

[GraphHydrogenMapTest](../validation/java/src/test/java/GraphHydrogenMapTest.java)
covers `graphedit-005` in
[ExtendedMolecule](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedMolecule.java).
Both mask methods fill a map from source atom indices to destination atom
indices. A missing atom is represented by −1. This map is separate from
the chemical atom map numbers stored on the molecule.

## Source and destination order

Prepare source neighbor helpers **before** constructing either mask.
Neighbor preparation can move simple H and their bonds to the end.
For the input atom order H, C, O, C the attached H at index 0 is swapped
with carbon at index 3. `getHandleHydrogenMap()` predicts [3,1,2,0] in
this example. The test verifies the resulting order against explicit
per-atom labels. An atom mask with length `getAtoms()` covers the
prepared prefix. Only that part of an oversized output buffer is
written. A bond-mask copy requires space for `getAllAtoms()` output
indices.

In a 2D query fragment, an unprotected simple H on a single bond can
be removed while a hydrogen-count constraint is added to its neighbor.
That H has no destination index. The conversion rules also account
for valence and existing query features. The tests use a freely valent
carbon without prior query constraints. A simple attached H produces
`cAtomQFNot0Hydrogen` in that case. Protection, a wedge, an isotope
and 3D coordinates are checked separately. Helper sorting can still
move retained atoms when conversion is disabled.

## Observations and independent controls

| Case | Pinned map | Final positions required by the copied graph |
| --- | --- | --- |
| C–O and C–H, keeping C and H in a 2D fragment | [0,−1,1] | [0,−1,−1] for one remaining atom |
| C–C–O and a hydrogen on the first carbon, omitting O | [0,1,−1,2] | [0,1,−1,−1] for two remaining atoms |
| Same case with protection or 3D coordinates | [0,1,−1,2] | [0,1,−1,2] |
| C–O–C with one H on each end, omit the last C and protect H | [0,1,−1,2,3] | [0,1,−1,3,2] because isolated H precedes attached H |
| Same selection without protection | [0,1,−1,2,3] | [0,1,−1,−1,2] |

The second example retains a C–C edge. Both original copy methods
reach the map mismatch independently of the missing endpoint in
[graphedit-001](graph-edits.md). Another fixture omits a coordination
link to Cu. Its H becomes simple only in the destination. These tests
check literal indices and use manual and automatic chemical map numbers
to distinguish surviving sites. A wedged H retained after a plain H
is removed must receive the vacated index.

The candidate follows the existing swaps and the old-to-new map returned
by table compression. A transient destination array is used only while
finishing a masked copy containing H. It is released in a finally block.
The original helper order matters. In a discarded experiment, preparing
neighbors before stereo rescue changed some copied wedges. No changes
to the chemistry or the chemical map numbers are proposed.

## Verification

Run `python3 scripts/project.py test-java` from a configured checkout.
Local checks used `javac -proc:none` and
`java -ea -jar <junit-console> execute` with the new test,
`GraphOverloadTest` and the four [graph edit tests](graph-edits.md).
All 18 methods passed twice on pin `8b796f0e`, on release 2026.12.2
and on upstream `4a80692d`. The candidate expectation failed only
in `normalizedCopy` on the unmodified builds. All 18 passed with
the isolated candidate, with the endpoint correction, with the
stereo correction, and with all three earlier graph edit candidates.
Each run used the matching expectations. The Java 8 snippet was
also run with and without the correction.

In a separate C–O/C–H bond-mask probe selecting only C–H, the endpoint
correction alone allowed the copy to complete with the stale map. With
both corrections it produced [0,−1,−1] for the unprotected fragment and
[0,−1,1] with protection. The map correction by itself leaves the
original missing-endpoint exception in place.

A scratch comparison on CHBrClF covered all 32 atom masks, five wedge
placements including none, both protection choices and both
delocalization modes. All 640 outputs agreed on chemical map numbers,
query flags, ordered bond endpoints and bond types, both against the
pin and with stereo rescue enabled on both sides. This check excludes
the deliberately changed index map. Full reaction mapping and
descriptor workflows remain outside this unit.
