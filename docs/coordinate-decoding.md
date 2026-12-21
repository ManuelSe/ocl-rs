# Coordinate-only decoding

[CoordinateDecodeAuditTest](../validation/java/src/test/java/CoordinateDecodeAuditTest.java)
compares the full reader with the separate conformer decoder on the
pinned release. Run `python3 scripts/project.py test-java` after setup.
The proposed outcome is checked separately by the correction suite.

The new-format relative encoding of a single horizontal F–Cl bond
should yield average length 1.5 and zero vertical displacement. The
full reader does. The separate path gives 1.2631639810959392 and
−0.00986816745433587 in the tested environment. The independent control
uses the defined scale and axis direction. Agreement with the full
reader on other cases is a consistency check only.

## Evidence and limits

The decoder is called on a new Conformer in
[ConformerSet](../upstream/openchemlib/src/main/java/com/actelion/research/chem/conf/ConformerSet.java).
Its destination is initialized from the previous pose. The separate
reader retains the old origin, treats a zero displacement as −1, adds
a default length to the bond sum, divides by the heavy bond count even
when zero and scales before hydrogen coordinates have been included.
Stereo assignment can also reverse the ends of a tree bond. The first
repair missed this case. With a seeded dichlorocyclohexane the largest
residual was about 3.97 units. Match a tree edge to its larger index
and take the smaller endpoint as its parent on the parsed canonical graph.

Six structures, 2D and 3D, relative and absolute, 8, 12 and 16 bits and
two destination initializations give 144 comparisons with a two-byte
offset. Count differences above 1e−12 coordinate units, a rounding
allowance for matching operations. The pin and 8172df5a differed in
126 cases and the isolated correction passed all 144. The target
graph was unchanged. A separate sweep over 15 structures, 50 layout
seeds and both position modes produced 1,500 differences before and
zero after. This includes a disconnected salt with a reversed stereo
bond. No conclusion is drawn about arbitrary atom orders, malformed
byte arrays or conformation quality.
