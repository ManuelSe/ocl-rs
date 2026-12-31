# Relative orientation of repeated biaryl axes

[Panel design](axis-counts-design.md) · [Full comparison](../reports/axis-counts.json) · [Earlier limitation](bond-axis-identity.md)

The [first proposal](https://github.com/Actelion/openchemlib/pull/313)
deliberately skips the orientation of pure axial groups when axes tie
before stereo ranking. In two identical disconnected copies the
like-oriented drawings gave different IDCodes after a joint inversion.
This is part of the known canonical-007 discrepancy. The local
follow-up canonical-011 depends on #313. Its review is held until
that exact parent is present in the merged history. A squash or a
changed parent needs a fresh comparison.

## Independent classes

In the [probe](../validation/differential/RepeatedAxes.java), paths
through Br and I give fixed references at either end. In one family
the first Br is replaced by N. That component must be counted
separately. The label is a reference for comparison, with no CIP
priority implied. Raw parity changes sign whenever one reference
is exchanged with its partner. Reconstruct both reference paths
after every atom permutation and after reading the canonical copy
and IDCode. Check all 16 atoms and 17 bonds per copy by total count,
one axis in every fragment, and the four local labels.

For each orientation and permutation, the [checker](../scripts/axis_counts.py)
requires the intended input configuration before comparing IDs.
For one group, sort the pairs of component type and orientation.
Compare with their joint inversion, retaining the smaller tuple if
relative inversion is allowed. Then sort the group tuples. This
removes arbitrary group numbers and preserves correlations across
copies. Absolute groups and the directed OR mode retain orientation.
For two identical copies in one AND group, the like pair and the
opposite pair must be distinct. Both ways of drawing either pair
must agree.

## Results

The main panel has 1,800 drawings covering absolute, joint AND,
joint OR, independent AND and directed OR. Each build also ran 1,152
two-group controls. Both JVM assertion modes gave identical captures.
A split means multiple IDs for one expected class within a condition.
The reverse test looks for the same ID across different classes in
that condition. No such collisions were observed.

| Build | Main panel splits | Two-group splits | Two-group starts sensitive to numbering or labels |
|---|---:|---:|---:|
| Pinned 8b796f0e | 52 | 44 | 268 |
| Parent 4a80692d and upstream 46b34fc3 | 52 | 44 | 268 |
| PR 313 ddfa0371 and prior integration d3574be8 | 47 | 44 | 268 |
| Follow-up 4f65c1aa and integrated tree 981ca87e | 0 | 44 | 268 |

The pin also loses OR on helper reconstruction in the 720 OR
drawings, consistent with [axial-001](axial.md). Both the canonical
copy and decode fail those comparisons. On the later builds, the
group and ID checks after copying and decoding all agreed.

For the two-group controls an earlier trial applied a count test
to each group independently. The number of sensitive starts grew
from 268 to 308, including 41 new failures. That trial was rejected.
The narrower correction uses counts only for a common group or
separate singleton groups of the same type. On these two-group
controls it preserved all 1,152 earlier raw rows. General ordering
of relative groups remains open.

## Additional checks

- In [a second probe](../validation/differential/AxisSpace.java),
  use two Br and two N variants with signed 90° twists. Counts
  for the two component types give nine directed classes, five
  after joint inversion and one under independent inversions.
  Across 384 drawings, the previous draft split 15 classes summed
  across settings. On the follow-up all classes and 768 canonical
  copy and coordinate replays agreed.
- [Helper warming](../validation/differential/AxisWarm.java) found
  no changes in 448 starts with CIP and all helpers on either
  proposal or either integration. The earlier pin loses OR.
- The eleven mixed and axial JUnit tests passed with the relevant
  expectations. In a 202-test comparison, only the old assertion
  of different IDs after joint inversion changed. Five editor
  controls have an [existing assertion-mode dependence](uniform-rings.md)
  under the pinned expectations. Their outcomes matched within each mode.
  The corrected expectations passed all six editor tests on both
  integration builds in both modes.
- The 454 proposal heads composed in four orders with 507 overlapping
  pairs, both with #313 and with the follow-up in its place. The
  latter contains the parent. The patches are dependent. The app
  checks both sets and blocks approval of the follow-up while
  the required parent is unresolved. No existing PR was changed.

## Repeat

Use a Java 21 JDK and a folder outside the index. Set each shell
variable named by the loop to its corresponding JAR. The draft and
integration JARs are local experimental artifacts. The source pin,
parent, upstream, parent draft, child draft and integration tree
identities are in the table. Compile once against the pin.

```bash
javac -proc:none -cp "$pin" -d "$out" validation/differential/{RepeatedAxes,AxisSpace,AxisWarm}.java
for name in pin master parent draft isolated combined integrated
do
  for mode in ea da
  do
    java -"$mode" -cp "$out:${!name}" RepeatedAxes > "$out/$name-$mode.tsv"
  done
done
python3 scripts/axis_counts.py "$out" validation/differential/RepeatedAxes.java pin master parent draft isolated combined integrated > "$out/result.json"
cmp "$out/result.json" reports/axis-counts.json
python3 scripts/test_axis_counts.py "$out/pin-ea.tsv"
for name in draft isolated combined integrated
do
  for mode in ea da
  do
    java -"$mode" -cp "$out:${!name}" AxisSpace
    java -"$mode" -cp "$out:${!name}" AxisWarm
  done
done
```

The table is descriptive and includes the remaining failures. The
reader rejects missing, duplicate and malformed drawings. Controls
also inject a collision and a changed decoded configuration.
