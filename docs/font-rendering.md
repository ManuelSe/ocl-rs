# Font changes and chemical label geometry

[FontRenderingTest](../validation/java/src/test/java/FontRenderingTest.java)
checks eight headless cases with original structures. Run
`MAVEN_ARGS=-Djava.awt.headless=true python3 scripts/project.py test-java`
after registration. The optional DejaVu Sans file, its SHA-256 and the
second invocation are documented in the [raster panel](draw-panel.md).
The default uses JDK logical faces. Only the starting face is replaced
in the physical profile. Neither profile needs a fixed glyph advance,
a screenshot baseline or a redistributed font.

## Geometry and controls

- A horizontal unit bond at length 40 in a 330 × 240 frame puts the
  right atom at (185, 120). The custom display label `ClWWW` is a wide
  text probe. The label size is 24 and the baseline is eight units
  below the centre. For an advance of w the origin is 185 − w/2.
  The protected area adds three units on either side and the frame
  margin adds four more. The visible ink must fit. With the explicit
  transform (scale 40, translation 100, 100) the centre is (140, 100).
- `vectorLabels` records the glyph vector sent to WMFGraphics2D before
  path conversion. Glyph codes and advances come independently from
  Java's selected font in the active rendering context. The origin is
  passed through a float and is checked within one float ULP.
  Unchanged repaints, a non-uniformly stretched font and the usual
  plain style for derived sizes are controls.
- `rasterBounds` checks that the nonempty ink of doubly labelled
  methylammonium, `[13CH3][15NH3+]`, falls inside the projected bounds
  at device scales 1, 1.25 and 2. No raster is compared across hosts.
- `legacyLimit` verifies the 16-unit cap and a caller limit of 12.
  At bond length 24 the main size rounds to 14 and a two-thirds
  annotation rounds to 9. Carbon-13, oxygen-18, nitrogen-15, positive
  charge and hydrogen counts exercise the small font.
- `svgNeighbours` checks the adjacent settings in both SVG modes. The
  main label size is 60% of the bond length rounded to the nearest
  integer. Lengths 15, 16, 17, 18 and 20 therefore select 9, 10, 10,
  11 and 12. The horizontal chloromethane fixture fixes the label
  baseline independently of any coordinate generation.

## Observed discrepancies

| Draft and method | Unchanged Java | Correction under review |
| --- | --- | --- |
| depiction-004 · `fontFace` | Switching to Monospaced, Serif or a stretched face reuses the first face's cached size. A supplied 24.25-point font is also treated as size 24. | Invalidate cached sizes when the active font is outside the derived set. Compare the unrounded size. |
| depiction-005 · `renderContext` | With the same font and text, scaling, rotation and fractional metrics changes leave the glyph vector in the first context. | Include the font rendering context in the reuse check. |
| depiction-006 · `legacySizes` | The deprecated Depictor reports size 9 but paints annotations at 14. The last request in 16, 10, 16, 10 leaves the graphics font at 16. | Record the active font on cache hits and clear stale entries on external font changes. |
| svg-007 · `svgInitialSize` | At lengths 16 and 17, the SVG group specifies 10 px but the chlorine text is measured and exported at 12 px. | Compare against the actual font when selecting a size. |

The committed assertions identify the unchanged results with `PIN`.
Each candidate is evaluated against its own corrected expectation.
The glyph, placement, size and containment controls stay active in both
sets. A separate local tetrachloromethane SVG pair rendered through
librsvg showed a bond touching the lower chlorine label in the original
and a gap after svg-007. This visual observation is renderer-specific.

## Verification and scope

The pin 8b796f0e, release 2026.12.2 (fca222ea) and snapshot 4a80692d
were tested on OpenJDK 21.0.10 in headless mode. The two expectation
sets were each run against each parent, each of four isolated fixes and
the combination. All 36 runs had exactly the predicted failure sets.
Reversing the application order produced identical sources. The four
standalone Java examples were compiled with `--release 8` and checked on
their respective parents, isolated fixes and combined builds. All 36
example runs matched their stated outcomes.

A supplemental local sweep gave the following counts on each build.
These comparisons are diagnostics for the candidates. The committed
tests use the independent checks above.

| Check | Mismatches before | With all four changes |
| --- | ---: | ---: |
| Fresh versus reused raster across faces, scales and fractional metrics | 44/50 | 0/50 |
| Same comparison with a fixed size-24 face | 7/10 | 0/10 |
| Legacy active font against the capped request | 3660/5776 | 0/5776 |
| SVG sizes for three compounds, both modes and lengths 4–64 | 12/366 | 0/366 |

The raster sequence used scales 1, 1.25, 1.5, 2 and 1 again, with
fractional metrics off and on. The five supplied faces were SansSerif,
Monospaced, Serif, horizontally stretched SansSerif and SansSerif
again. The legacy sequence requested a, b, a, b for every ordered pair
from 1 through 19 and four font selections. The SVG sweep used
chloromethane, bromomethane and tetrachloromethane.

JaCoCo 0.8.13 on the eight pinned tests covered 40/67 Depictor2D lines
and 13/26 branches, 37/55 Depictor lines and 12/16 branches, and 89/123
SVGDepictor lines and 16/24 branches. All lines in the three size
setters and width methods were entered. The prior contrast, raster,
SVG and WMF checks plus this panel passed 64/64 on each combined
build with the physical font, and in both profiles on the merged191
integration. Earlier fixes used their corresponding expectations.

The legacy API accepts Graphics at compile time. Its stroke code has
required Graphics2D since the early implementation. A plain WMFGraphics
probe threw ClassCastException while setting the stroke. The checks
use WMFGraphics2D and leave plain Graphics support unresolved. Font
shaping across scripts, printer drivers, missing glyphs, actual display
hardware and publication-quality appearance are outside this panel.
