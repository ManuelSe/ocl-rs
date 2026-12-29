# Explicit hydrogen geometry through Fragmenter3D

## Centering and dimensionality

[FlatFragmentTest](../validation/java/src/test/java/FlatFragmentTest.java)
places acetylene with a 1.20 Å C–C bond or a regular benzene hexagon
of side 1.39 Å in either of two perpendicular planes. No 2D structure
writer is used. The independent expectations are that a rigid rotation
preserves the lengths and that each carbon bears one hydrogen if ordinary
hydrogens are requested. Test three heights, two atom orders and both
hydrogen options, giving 24 records per plane. The probe reads the
coordinates together with the IDCode using IDCodeParser(false).

Fragmenter3D explicitly offers to include H in a 3D fragment. It centers
the atoms before constructing Canonizer. Every z coordinate can then be
zero, even when the input has nonzero z. Canonizer normally treats this as
a drawing. Its default 2D encoding rescales the coordinates and omits
ordinary H positions. A horizontal acetylene fragment at z = 4 consequently
returns two carbons 1.50 Å apart. Rotating that axis into z gives four
atoms and 1.20 Å. This was reproduced in the Java 8 example on the pin,
release and snapshot. For benzene at z = 0 the added H positions can
retain small nonzero z components. Preserve this observation explicitly.

The frag3d-005 proposal requests COORDS_ARE_3D in the fragment writer,
retaining the usual handling for a flat drawing containing a stereo
or crossed bond. This is an encoding fix with a limited scope. For
affected inputs the stored coordinates and comparisons based on them
can change. No in-tree client of the fragment builder was identified.

## Stereo controls

[StereoStorage](../validation/differential/StereoStorage.java) supplies
16 drawings with three offsets, tilted or flat, with or without H.
The artificial tilts test representation only. The two ID columns are
the fragment code and the code obtained after decoding. Compare each
column with its counterpart on the parent. This is a regression control,
not an independent stereochemical assignment.

| Change at 4a80692d | Stored IDs changed | Recomputed IDs changed | Lost H cases |
| --- | ---: | ---: | ---: |
| No change | 0 | 0 | 18 |
| Force 3D unconditionally | 12 | 21 | 0 |
| Force only the coordinate encoding | 0 | 21 | 0 |
| Keep flat wedge and crossed-bond interpretation | 0 | 0 | 3 |

The middle two alternatives were rejected. For example, an unspecified
double bond can acquire a configuration from the placement of its
neighbors. Forcing only the coordinate payload also leaves the reader
with a different geometry interpretation. The proposed change retained
all 96 tilted control records byte for byte. The three remaining losses
concern ClC=CCl with an unspecified double bond drawn crossed. Such
drawings can still lose scale and H positions. Avoid treating this as a
general fix for storing 3D data alongside 2D stereo annotations.

## Assembly controls

[FragmentHydrogen](../validation/differential/FragmentHydrogen.java) uses
nine molecules at 30 placements. The 27 points on the integer cube
from −1 through 1 include the origin. The three additional placements
lie on the assembler's reference direction. Check valence, charge
at the H parent, H attachment, equal lengths and the [model angles](hydrogen-assembly.md).
Before encoding allow 0.10° for rounded angle constants and 1e−10 Å
between equivalent bond lengths. For the encoded fragment allow 0.20°
and 0.003 Å respectively for coordinate quantization. Test a hydrogen-free
control at each placement. Separately, deliberately request a preview
at index −1, catch the bounds error and retry insertion. This last
check measures recovery from invalid input.

| Build | Correct assembly | Correct after storage | Correct retry |
| --- | ---: | ---: | ---: |
| Pin, 2026.12.2 and parent, each | 125 | 123 | 0 |
| hassembly-001 alone | 233 | 231 | 0 |
| hassembly-002 alone | 150 | 148 | 0 |
| hassembly-003 alone | 125 | 123 | 8 |
| Pooled hydrogen changes | 270 | 268 | 270 |
| Fragment writer change alone | 125 | 125 | 0 |
| Both groups in tree 6a5b4fee | 270 | 270 | 270 |

The two losses after the hydrogen corrections were borane at (0,0,±1).
The three assembly changes and the fragment writer affect different
operations. One can be checked without the other by examining the
coordinates before encoding. Keep the assembly group at S3-B. The
methane count error reaches a stored fragment, while fallback orientation
and recovery from an invalid preview have different implications.

## Reproduction

With JDK 21 compile the two standalone classes against the parent and
use each selected build on the runtime classpath. FragmentHydrogen
prints counts in assembly/storage/retry order and exits nonzero on any
remaining discrepancy. StereoStorage prints nine columns. Compare the
first four keys, columns five and six for identity, seven and eight for
atom retention and the last for the coordinate string.

```sh
javac -cp "$parent" -d "$out" validation/differential/FragmentHydrogen.java \
    validation/differential/StereoStorage.java
java -ea -cp "$out:$build" StereoStorage
java -ea -cp "$out:$build" FragmentHydrogen
```

The unit test ran on the three unmodified builds, the isolated change,
the pooled fragment writer and the integration. The corrected assertion
failed for the centered plane only on the unmodified builds. Both
assertions passed with the corrected writer.
