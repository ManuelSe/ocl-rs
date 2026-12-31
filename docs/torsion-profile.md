# Symmetry and local torsion profiles

[TorsionProfileTest](../validation/java/src/test/java/TorsionProfileTest.java)
uses a [test bridge](../validation/java/src/test/java/com/actelion/research/chem/conf/TorsionProfileAccess.java)
for the package-private
[TorsionInfo](../upstream/openchemlib/src/main/java/com/actelion/research/chem/conf/TorsionDB.java#L669)
class. Each synthetic row is local and freshly allocated. No global
database settings, resource tables or cached profiles are changed.

## Angular controls

For each integer degree in a turn, reduce it modulo the period. In a
mirror class also take the smaller of the remainder and its complement.
Match this representative to the input centers, exchanging left and
right extents for a reflected peak. Keep the corresponding weight.
Enumerating output positions counts fixed centers exactly once.
The input periods and reflections come from the definitions in
[TorsionDetail](../upstream/openchemlib/src/main/java/com/actelion/research/chem/conf/TorsionDetail.java).

| Profile | Period | Mirror | Input bins |
| --- | ---: | --- | ---: |
| C1C1 or C1D1 | 360° | No | 72 |
| C1D2 | 180° | No | 36 |
| D1D1 | 360° | Yes | 37 |
| D1D2 or D2D2 | 180° | Yes | 19 |

Sixteen profiles vary the inclusion of the first and last test peaks.
Each of the 72 five-degree bins maps back to a distinct value for each
input index. For an asymmetric full-turn profile the reflected centers
of 23° and 239° are 337° and 121°. Reflecting twice restores the
profile. This last property alone cannot detect the known
[histogram shift](torsion-bins.md). The single-reflection and
[period checks](conformer-api.md) remain separate.

## Merge controls

* Twelve interior pairs test gaps of 14°, 15° and 16° at span 15°.
  The pin includes equality. Repeating the merge leaves the result
  unchanged. At weights 25 and 75 the first two means are 41.5° and
  42.25°, both rounded to 42°.
* Twelve mirror cases use a peak 4° from either fixed endpoint and
  spans of 7°, 8° and 9°. Combining the two symmetric peaks increases
  the represented weight from 100 to 125. Normalizing gives 40 and 60.
* At both periods a pair at −4° and 2° with respective weights 75
  and 25 has mean −2.5°. Rounding toward the higher integer on the
  positive unwrapped scale gives a center two degrees before the turn.
  Cases rounding to or beyond the turn require separate checks.

Changing the span condition on a temporary pin copy to exclude equality
failed all three merge tests. The orbit and inversion tests still passed.
These checks cover the discrete transformations and compatibility behavior.
They establish no physical distribution for a molecule and do not test
the continuous [spline endpoints](torsion-seams.md).
