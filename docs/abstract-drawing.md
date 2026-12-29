# Headless depiction and drawing controls

[AbstractDrawingTest](../validation/java/src/test/java/AbstractDrawingTest.java)
covers the base depictor, SVG, the legacy AWT depictor, Java2D and the common
drawing-object API. All fixtures are synthetic. The pin is 8b796f0e.
No screenshot or measured glyph width is used as an expected value.

## Geometry

The three atoms of ethanol are at (−2, −1), (1, 3) and (4, −1).
Both bonds are 3–4–5 triangles. The atom envelope is six units wide
and four high. Simple validation considers the atom positions alone.
A target bond length of 20 gives a fourfold enlargement about the box
center, limited by either dimension of a smaller view. A high-resolution
request for 7½ uses 256 units per bond-length unit.

The first test fits into a view centered at (70, 60). Its origin after
fitting is (58, 52). Revalidating inside a containing rectangle
with inflation disabled returns null, as does validating an empty molecule.
A subsequent half-scale and translation by (−9, 7) put the origin at
(20, 33). Both cached and newly calculated bounds must agree and all
source coordinates must stay unchanged. The tolerance of 10⁻¹⁰ drawing
units allows floating-point roundoff at this scale. Both line constructors
are checked against literal endpoints.

## Display controls

A small recording subclass exposes the text and circles sent to a backend.
Both constructor paths are exercised. The default label size factor is
one and the Java label convention is 60% of the displayed bond length.
An override of 30 after scaling and a factor of 1.5 give 27 drawing units,
while the atom envelope stays fixed. A zero override restores normal
sizing. With implicit hydrogen enabled the hydroxyl has an H and an O.
Hiding that H and restoring it on the same renderer checks mode changes.
The integer color override and the deprecated color overload are checked
against exact label colors. Clearing the override must restore the same
output as a fresh renderer.

At alpha 128, black over white retains 127 of 255 in each channel. The
same mask is tested over yellow and cyan. A transparent red entry is
skipped and a fully opaque entry retains its color. The default circle
diameter is one displayed bond length. Explicit radius inputs of ¼ and 1
are characterized separately using Java's 1.2 diameter multiplier. Direct
highlight calls follow neighbor preparation and use arrays indexed by
heavy atom. The test uses an opaque background and checks RGB channels.

The SVG check uses a positive, zero-origin viewport, a fixed identifier
and no invisible event objects. A visible O and the bond stroke must
both have the requested RGB triplet. On a separate transparent raster
the AWT text control checks for new ink in an initially blank region,
with empty margins on both sides. Java2D reports its active text size.

## Calls and scope

- `ExtendedDepictor.paintStructures` sets display mode and the common
  label bond length before drawing. Layout also applies incremental
  transforms to individual depictors. `JStructureView` and
  `FXStructureView` supply text factors and atom highlights.
- `GenericEditorArea` checks hits and uses an initial mouse position
  during dragging. A mixed list of text and an arrow exercises these
  calls through `AbstractDrawingObject`. Both are rendered and highlighted
  with a fixed selection color. Two pointer updates after one initiation
  must give the final displacement (10, 25). The original locations must
  miss and both arrow endpoints must move together.
- The direct-call inventory is distinct from implementation entry.
  The abstract drawing methods dispatch to concrete subclasses.
  See [drawing objects](drawing-objects.md), [SVG](svg-semantics.md)
  and [font rendering](font-rendering.md) for separate defect cases.
  No new discrepancy was isolated here.

## Focused verification

Compile the test using Java 21 with the pinned library and JUnit Platform
Console on the classpath. Run the console with `-ea -Djava.awt.headless=true`
and `execute --select-class AbstractDrawingTest`, supplying the compiled
test directory and each library JAR on the console classpath.

Seven of seven passed twice on the pin and once each on 2026.12.2,
4a80692d and the local combined build d761eb31. The focused Evidence
scan found 55 distinct public call targets, including all 26 remaining
public-chain depiction targets without explicit calls in the prior report.
In a temporary test copy, changing the translated x origin, fractional
fit, blended gray, oxygen size, stroke color, drag displacement and Java2D
text size caused all seven tests to fail.
