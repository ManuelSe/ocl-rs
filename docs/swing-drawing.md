# Swing structure drawing commands

`SwingDrawingTest` captures Java2D shapes, stroke state, text placements
and image arguments before rasterization. Its graphics recorder extends
WMFGraphics2D and intercepts drawing calls before conversion into WMF
records. This tests the SwingDrawContext adapter and GenericDrawContext
contract without a window, screenshots, native input, fixed font metrics
or rendered pixel comparisons. The [WMF checks](wmf-export.md) cover the
separate export layer.

## Geometry

- A horizontal carbon pair 60 units apart must produce one, two or three
  parallel strokes for single, double or triple bonds. Default spacing
  is 15% of bond length and thickness is 6%. The triple bond must be
  centered. A query bridge uses the 60% distance fallback for average
  length and a dash interval three times stroke width. The original
  bond order, coordinates and bridge minimum are checked after painting.
- A solid wedge 72 units long widens to 16 units. Its triangular and
  trapezoidal halves meet at a shared 8-unit edge. Both the generic
  depictor through Swing and the direct Java2D depictor are tested.
  This fixture specifies wedge geometry only, without a stereochemical
  assignment for the isolated pair.
- A transformed reaction arrow spans the vector (60, 80). The shaft
  length is 100 and the expected width is 2. The four head vertices
  come from axial and perpendicular projections of this vector. The
  original hit-test coordinates remain usable.
- Polygon winding, ordered vertices, closure, fill and outline are
  inspected even after the source polygon is reused. Rectangle and
  circle assertions use the submitted bounding box and operation.
  The checks account for the optional half-unit macOS offset on some
  outlines. Native macOS rendering was not exercised.

## Graphics state

A pre-existing dashed stroke with a custom phase must be restored after
a dotted line. Round caps and joins, fractional widths, negative-width
rejection and ordinary solid lines are covered. Swing treats the supplied
RGB as opaque and keeps paint and color synchronized. Palette checks
use the current UI defaults. Text style is checked with logical fonts
and centering uses the recorded vector's logical width. The only float
tolerance for centering is one unit in the last place of the submitted
origin. The image tests check ARGB allocation and the source and destination
corners for whole, cropped and scaled transfers.

A zero-width solid stroke is accepted. The dotted call rejects an
all-zero dash array. A separate headless process confirmed this boundary
for a bridge bond in both Java2D paths after setting the global line-width
factor to zero. No normal caller requiring that setting was identified.
The suite records this limitation without changing global style settings
or proposing an upstream change.

## Verification

Headless `Evidence` mapped 89 signatures, including all 25 GenericDrawContext
methods and all 26 SwingDrawContext entries. With assertions enabled,
`Challenge` passed nine parameterless checks twice on 8b796f0e, then on
release fca222ea, parent 4a80692d and union38 on 2f7778c56. The pin also
passed with Turkish locale settings. A temporary copy of SwingDrawContext
was challenged by removing path closure and stroke restoration, omitting
horizontal centering and substituting source width for destination width.
Seven checks detected these changes. The pin and upstream source were
left untouched.
