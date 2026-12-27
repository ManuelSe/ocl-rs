# Windows metafile export

`WMFExportTest` exercises `MetaFile` through its concrete `WMF` writer,
`WMFGraphics` and `WMFGraphics2D`. The production example is
`ClipboardHandler.writeMol2Metafile`. The test follows its 300 × 200
`Depictor2D` path without a native clipboard. A sketch attachment uses
`MFCOMMENT`. Binary payload tests include high-bit bytes, odd lengths and
the largest unsigned 16-bit count.

The test reads the emitted bytes independently. It checks the
[standard header](https://learn.microsoft.com/en-us/openspecs/windows_protocols/ms-wmf/d169108a-e3fe-436a-bb44-bea61a46ce56),
little-endian word counts, record bounds, largest record, handle use and
[termination](https://learn.microsoft.com/en-us/openspecs/windows_protocols/ms-wmf/3aa35974-e899-4acc-892a-47a2300948af).
Damaged headers, record lengths, truncation and missing end records must be
detected. Literal operation numbers and hand-computed coordinates,
COLORREF bytes, dash intervals and bitmap scan lines are used as oracles.
Raw records are checked separately from the Java2D adapters. The reader
only handles the subset exercised here.

## Findings awaiting review

The `PIN` branches preserve current Java observations, including exceptions.
The alternative assertions describe the expected behavior for each isolated
correction. The tests leave the accepted reference data unchanged.

| ID | Methods | Evidence and proposed scope |
| --- | --- | --- |
| wmf-001 | `highByteLabels`, `fontNameBytes` | A signed low byte overwrites its neighbor when the two bytes are packed. For example `°C` becomes `B0 FF` instead of `B0 43`. Masking the low byte retains the original single-byte encoding. The [text record](https://learn.microsoft.com/en-us/openspecs/windows_protocols/ms-wmf/96531e1a-1875-49e5-b797-b4c4c50fa789) length, alignment and trailing coordinates are checked separately. |
| wmf-002 | `repeatWrite` | The second export of an unchanged one-command drawing grows from 34 to 40 bytes. A subsequent line is placed after the first end record. Writing the end record to the output stream keeps the buffer reusable. An empty file still needs a maximum record size of three words. |
| wmf-003 | `signedVertices`, `closedPath`, `curvesAndContours` | Adding half a unit and truncating shifts negative integer vertices. The closing point is truncated separately, so a rounded rectangle can start at y = 10 and close at y = 9. Rounding the vertices and reusing the first point preserves closure. |
| wmf-004 | `dashedStroke`, `queryBridge` | Only solid strokes reach the pen. A scaled 6-on, 4-off line loses all three dashes. For a carbon query bridge, only the central label is exported. Filling the positive-width dashed stroke outline recovers the bond. Empty outlines and disabled pens are skipped. |
| wmf-005 | `portraitMirror`, `horizontalMirror`, `verticalCrops` | Horizontal mirroring uses the height as a row stride. The 2 × 3 case throws and a 3 × 2 case changes rows. Separately, the two background overloads place the source rectangle differently. Both corrections are required for mirrored crops. |
| wmf-006 | `attributedInteger` | The integer overload calls itself. A test subclass stops at the first recursive call. A separate unguarded example produces `StackOverflowError`. Delegating via float coordinates gives the same polygon data as the existing float overload. |

### Query bridge check

`AbstractDepictor` selects the dotted path for `cBondQFBridge`.
`Depictor2D` installs a dashed `BasicStroke`. A Java2D raster supplies
a separate check at the first dash and the adjacent gap, clear of the label.
The tests check coverage of those points in the
[exported polygons](https://learn.microsoft.com/en-us/openspecs/windows_protocols/ms-wmf/941630ee-85e6-4a0f-b02f-1c534b3fa9f8)
without requiring identical font outlines. The control single bond remains
a single line. LibreOffice Draw 25.8.5.2 independently imported the WMF
with the label alone before correction and the label plus five dashes
afterwards.

### Why the two bitmap changes are together

The [WMF source rectangle](https://learn.microsoft.com/en-us/openspecs/windows_protocols/ms-wmf/e666a66f-b29d-4adb-82da-e00eaf032ea6)
starts at the upper left. A positive-height device-independent bitmap is
stored bottom-up. These are separate conventions. A vertical flip moves
the upper edge to the image height minus the original lower edge.
Selecting the top row of an opaque red, green and blue image with a white
background displayed blue in LibreOffice. Without a background it displayed
red. The corrected exports both displayed red.

An additional local comparison used every in-bounds nonempty rectangular
crop of images of width and height 1 through 5. Each pixel was numbered
in row order. Both source axes and both destination axes were independently
reversed, with and without a background. The WMF bitmap and offsets passed
to `stretchBlt` were compared with the equivalent
[Java2D drawImage](https://docs.oracle.com/en/java/javase/22/docs/api/java.desktop/java/awt/Graphics.html)
on a buffered image at unit scale.

| Variant | Wrong pixels | Exceptions | Previously passing cases lost |
| --- | ---: | ---: | ---: |
| Original | 20,824 | 6,288 | 0 |
| Width as row stride only | 21,840 | 0 | 36 |
| Source y offset only | 5,728 | 6,288 | 36 |
| Both changes | 0 | 0 | 0 |

The 36 cases are the same in both isolated runs. For example, a 4 × 2
image numbered 1 to 8 should yield 6 and 5 when the left half of its
bottom row is mirrored horizontally. The original row swap places those
pixels in the wrong row, then the wrong y offset selects them again.
`mirroredCropCancellation` keeps that example as a passing control.
All 39,200 comparisons passed with both changes on the pin and snapshot.

## Verification and limits

Run `mvn -f validation/java/pom.xml -Dtest=WMFExportTest -DargLine=-Djava.awt.headless=true test`
with the project's pinned jar available. The 31 tests include geometry,
transforms, inherited drawing state, clipping bounds, masks, solid colors,
image filters and text. The pin (8b796f0e), 2026.12.2 release and snapshot
(4a80692d) exhibit all six issues. Each proposed change was checked alone
on the pin and snapshot against both sets of assertions. The combined
changes pass all corrected assertions. The external viewer and larger
crop sweep were separate local checks.

This evidence does not establish native Windows clipboard or GDI playback,
arbitrary character sets, device-dependent hairlines, fractional alpha,
all graphics contexts or out-of-bounds source rectangles. The clipboard
path draws ordinary atom labels as glyph outlines. The raw text and
attributed-string cases concern callers of the public graphics APIs.
