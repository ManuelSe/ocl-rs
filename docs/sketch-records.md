# Sketch molecules and reactions

[SketchRecordsTest](../validation/java/src/test/java/SketchRecordsTest.java)
calls all eleven public static operations of
[Sketch](../upstream/openchemlib/src/main/java/com/actelion/research/util/Sketch.java).
The implicit constructor has no format behavior. The
[clipboard paths](../upstream/openchemlib/src/main/java/com/actelion/research/gui/clipboard/ClipboardHandler.java)
produce molecule bytes and consume both molecule and reaction buffers.
The tests use generated records and temporary files. No system clipboard
or third-party application is involved.

## Independent checks

The test writes byte tags with little-endian lengths, 32-bit floating
point atom positions, Pascal strings and 16-bit indices directly. These
examples use the Sketch dialect recognized by OCL. Vendor compatibility
and precedence in arbitrary documents with multiple flags remain unverified.

- `independentRecords` checks a formate drawing with carbon-13, map
  number 301, two different C–O orders and one negative oxygen. A
  one-molecule record does not decode as a reaction. An empty drawing
  has no molecule. Two arrow types are tested with the product before
  the arrow and the reactant after it in the byte stream. The spatial
  positions determine which side is which.
- `fileStreamAndBuffer` checks buffer, stream and file encoders against
  each other, then file recovery. The four participants include opposite
  configurations, an unchanged second participant on each side and
  map numbers above 255. The older `createSketchFromReactionOLd` encoder
  is included for this well-spaced layout only.
- The small drawings distinguish positions and test storage. They
  are not proposed reaction mechanisms. The graph, parity, charge and
  mapping checks are exact. IDCode comparisons supplement these checks.

## sketch-001 · localChirality and drawingFlags

For the wedges, place F, Cl and Br in that index order clockwise in the
downward-positive drawing frame. With the first bond pointing out and
the implicit H behind, parity 1 is expected. Reversing the wedge gives
parity 2. An unmarked wedge represents a racemate, while the drawing
flag denotes an absolute configuration. This convention follows
[Molecule.setToRacemate](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Molecule.java#L3676)
and OCL's own Sketch export.

The writer emits a chiral object inside the molecule. The inner reader
recognizes it, but the outer reader marks the result racemic whenever
the outer flag is absent. Both enantiomers of `C[C@H](Cl)O` lose their
absolute assignment. The conversion changes the IDCode even though the
wedge direction survives. The reaction path already respects this local
flag. The proposal holds components until the outer flag is known.
A global flag still applies to all. Without one, a marked and an
unmarked component are treated separately in a mixed drawing. With
no flags anywhere the previous joint racemic behavior is kept. Temporary
storage increases with the number of components.

## sketch-002 · coordinateRange and coordinateControls

Place the carbon marker at x = 8 and oxygen at x = 9. With a target span
of 4,000 the two positions become 32,000 and 36,000. The latter wraps to
−29,536 in a signed short. The arrow and molecule bounds use shorts.
One participant is reported on each side but the roles are reversed.
The same issue occurs at three vertical offsets. Five safe horizontal
offsets, including negative ones, retain the expected roles and spacing.
A separate single-point export produces NaN at the origin and infinity
at (3, 3).

The proposed current writer rebases the copy when scaled coordinates
would overflow. The right margin allows 10 units of spacing and a
300-unit chiral label. Tall layouts may use a smaller scale to allow a
10-unit half-height for plus signs. Read the two plus rectangles and
the arrow directly from the records, checking that each separates its
neighbors. The tall case reaches 32,767 at the bottom of the second
plus sign. Skip non-finite scaling for zero-sized drawings. Check finite
point positions and the established offsets of a two-atom drawing.
The older encoder is unchanged. No layout guarantees are made for
overlapping participants or distances below the drawing resolution.

## sketch-003 · readerGrowth and chainControls

Use a linear N-to-O chain with carbon interiors. For n atoms require
exactly n − 1 bonds, each between successive indices with order one.
Sizes 2, 255 and 256 succeed. At 257 and 513 the first coordinate
beyond index 255 raises an array bounds exception. The atom storage
grows on insertion but the table mapping atom indices to object
numbers retains its initial length. Grow this table at the same time,
preserving earlier entries. Size 513 exercises two growth steps. No
extension of the format's own index ranges is assumed.

## Verification

Compile against JUnit standalone and the OCL JAR, then run
`java -ea -jar junit.jar execute -cp classes:ocl.jar -c SketchRecordsTest`.
The checked-in version records reference behavior. An isolated copy
with `PIN = false` asserts the proposed results. No cases were skipped.

| Build | Characterization | Proposed assertions |
| --- | --- | --- |
| Reference 8b796f0e | 8/8 twice | 5/8 |
| Comparison 4a80692d | 8/8 | 5/8 |
| Combined 1d7f6d4a | 8/8 | 5/8 |
| Comparison plus each individual correction | — | 6/8 each |
| Comparison plus the two reader changes | — | 7/8 |
| Comparison plus all three in forward and reverse order | — | 8/8 each |
| Reference plus all three | — | 8/8 |
| Combined plus all three | — | 8/8 |

All six application orders produced identical Java source. Each Java 8
example was compiled and run across the eleven proposal configurations
above. Only the corresponding change affected each example. The two
stereo booleans changed from false to true, the reported reactant and
finite-coordinate check changed from 8 and false to 6 and true, and
the bounds exception was replaced by 257 atoms and 256 bonds. These
findings were submitted together in [PR 358](https://github.com/Actelion/openchemlib/pull/358).
