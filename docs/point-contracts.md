# Pharmacophore point contracts

[PointContractTest](../validation/java/src/test/java/PointContractTest.java)
exercises concrete point methods directly alongside the
[vector tests](pharmacophore-vectors.md). Run
`python3 scripts/project.py test-java` after registration.

## Independent geometry and representation

* PharmacophoreCalculator should find one aromatic ring in benzene and
  none in cyclohexane. Six vertices evenly spaced around (2, −3, 4) Å
  have that centroid. Moving one vertex by 0.6 Å moves the centroid by
  0.1 Å, independent of the order or chosen reference atom. The ring
  record keeps member order through remapping. For a three-vertex
  aliphatic group at 0°, 60° and 120°, the centroid offset from the
  hexagon center is (r/3, r/√3, 0). The opposite group negates it.
  AliphaticPoint is constructed directly. The calculator doesn't emit it.
* Ring, aliphatic, simple receptor and isolated sodium charge points
  ignore orientation. A reversed trial vector still gives similarity
  one and the directional derivative leaves a seeded array untouched.
  Feature matching is separate. A simple receptor ring matches the
  aromatic feature and rejects the aliphatic one.
* NegativeReceptorImage creates simple points with ID −1 and absolute
  coordinates. Six functionality codes are checked with an independent
  Base64 payload of three big-endian doubles. Direct decode, fromString
  and ShapeVolume decoding are compared. Atom remapping is exercised
  only after assigning a real index. Copies retain their original data.
* The donor from explicit methanol points along the O–H unit vector
  (0.6, 0.8, 0). A quarter turn about Z and scaling by ½ gives
  (−0.4, 0.3, 0). Reversing endpoint indices negates the direction.
  For a unit bond with transverse Z probe, differentiating the raw
  directional dot product times 0.75/3 gives ±0.25 per Å. This special
  case agrees under both conventions in the
  [bond gradient audit](bond-direction-gradients.md). It makes no
  claim about differentiability of the clipped score at zero.

## Reproduction and controls

Five JUnit tests passed with assertions enabled twice on 8b796f0e.
Two observations correspond to existing findings. The pin loses fields
when restoring a [simple point](shape.md) through fromString (shape-002)
and returns null for a rotated aliphatic direction (ppoint-003).
Separate test copies were compiled with these expectations.

| Build | OLD_DECODER | NULL_LIPO | Passed |
|---|---|---|---|
| 8b796f0e | true | true | 5/5 |
| 2026.12.2 | false | true | 5/5 |
| 4a80692d | false | true | 5/5 |
| Combined d761eb31 | false | false | 5/5 |

Running each extreme against the opposite expectations failed only
receptorRecords and noOrientation. Changing the independently expected
centroid height to 4.2 Å on a temporary copy failed only aromaticCenter.
The upstream decoder correction c3e48180 and the existing aliphatic
proposal account for the differences. No new upstream issue is proposed.
