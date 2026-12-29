# WMF drawing state across graphics copies

[WMFCommandsTest](../validation/java/src/test/java/WMFCommandsTest.java)
extends the [WMF export checks](wmf-export.md) with standard metafile
commands for a synthetic reaction scheme, atom labels, wedges and color
swatches. Little-endian file records are read independently of the writer.
The checks cover logical coordinates, polygon point counts and ordering,
arc direction, selected objects, fonts, text packing, fill modes, image
placement and bitmap payloads. A filled wedge has three explicit corners
and implicit closure. Glyph polygons are compared with the same JVM's
explicit outline to avoid assuming a particular installed typeface.
The unsupported-mode check records the absence of output for area
copying, paint and XOR mode requests and the basic adapter's attributed
text overload. These are limitations of the adapter.

## wmf-007 · Graphics copies

A graphics copy should initially match its source. Changes made to the
copy must leave the original drawing state intact. With a one-to-one
viewport and window extent, subtracting the window origin from the
text position gives the output position. The tests also track selected
WMF objects using the first free handle slot.

| Operation | Observed | Independent expectation |
| --- | --- | --- |
| Draw CO at (1, 1) after translating by (10, 20) | Black at (11, 21) | Black at (11, 21) |
| Copy, translate by another (30, 40), draw O in red | Red at (41, 61) | Red at (41, 61) |
| Draw CO again on parent while child is live | Red at (21, 41) | Black at (11, 21) |
| Alternatively dispose the child first | Red at (41, 61) with child font and pen | Black at (11, 21) with parent font and pen |

The original context adds its own translation during restoration.
After disposal the context count drops to one and restoration is
skipped. Text color is absent from the shared state and all three initial
object handles are registered as pens. A separate rectangular clip case
and three nested contexts exercise the related restoration paths.
The proposed correction tracks color and handles separately, sets the
window origin directly and reapplies clipping after switching contexts.
The clip moves in user space when the origin changes, keeping its
device position fixed.

## Differential and verification

Run the supplemental [copy comparison](../validation/differential/WmfGraphicsCopies.java)
with Java 21 and the library under examination.

```sh
java -Djava.awt.headless=true -cp "$OCL_JAR" validation/differential/WmfGraphicsCopies.java
```

Seed 715 drives 100 groups of 30 draws, first across three nested
contexts, then two and finally one. The same operations are applied to
independent Java2D contexts on a buffered image. Translation, text color
and rectangular clip commands are compared after each draw. The existing
extra unit at the adapter's right and bottom edges is removed before
comparison. This tests preservation of the clip under context switches,
without judging the adapter's edge convention.

| Agreement out of 3,000 | Original | With wmf-007 |
| --- | ---: | ---: |
| Window origin | 276 | 3,000 |
| Text color | 2,160 | 3,000 |
| Clip | 1,760 | 3,000 |

Results agreed across the pin 8b796f0e, release fca222ea, parent
4a80692d and union39 on 2f7778c56. The twelve parameterless checks
passed with pinned observations on all four builds, twice on the pin.
Exactly three checks rejected the corrected expectations before the
patch and the original observations afterward. With the patch all 43
new and prior WMF checks passed using the corresponding expectations
for wmf-001 through wmf-006. The proposed crop change in wmf-005 applies
to different lines. The draft example was run separately on all four
builds before and after patching. Evidence resolved 103 signatures,
including 76 previously unmapped. The abstract MetaFile constructor
remains indirectly exercised.

The issue is demonstrated for direct WMFGraphics callers. The routine
clipboard path uses WMFGraphics2D and no routine clipboard failure is
claimed here. No chemical graph is modified. The study covers serial
interleaving on one writer. Native playback, concurrent access, switching
files mid-copy and per-copy independence for custom global metafile
settings such as viewport size are outside the evidence.
