# Depiction checks

[DepictionTest](../validation/java/src/test/java/DepictionTest.java) exercises
SVGDepictor and Depictor2D at pin 8b796f0e. Run the integrated Java suite
with `JAVA_TOOL_OPTIONS=-Djava.awt.headless=true python3 scripts/project.py test-java`.
The isolated headless Maven run passed all five methods in a 55-test branch
suite with zero skips.

- At 320 × 200 pixels, parse SVG as XML and check the viewport and text
  anchors. Carbon-13 methanol requires a mass superscript, methyl subscript
  and two hydrogen labels. Suppressing implicit hydrogens should preserve
  the carbon isotope and oxygen. Ordinary methanol lacks the isotope label.
- For I, Br, Cl, F in descending priority around carbon, @ corresponds to S
  and @@ to R. The pinned layout uses a filled wedge for the former and
  multiple short strokes for the latter. Suppressing CIP leaves the wedge.
- At 160 × 120 and 320 × 120 pixels, check nonempty raster ink and blank
  borders on white. Opaque marking adds the requested color. Transparent
  marking leaves no pixels of that color. No exact font raster is assumed.

## depiction-001 · pending review

Draw `[13CH3]O` with SVGDepictor, display mode 0, atom highlight ARGB
`[0xff11cc99, 0]`, default radii and maximum average bond length 44.
The circle behind atom zero and the C text both have fill
`rgb(17,204,153)`. Where the text lies over the circle, its contrast ratio
is exactly 1 and it cannot be distinguished from the background.
The expected condition is distinct foreground and background.
`highlightContrast` characterizes the failure and will flag a change.
`foregroundControl` checks normal and alpha-zero foreground behavior.

In AbstractDepictor.paint, COLOR_INITIALIZE sets the cached foreground.
hiliteAtomBackgrounds writes RGB directly at line 781. setColorCode
can then return early at line 2591 with the cached foreground unchanged
while the renderer still uses the highlight. The affected scope beyond
this SVG case remains to be checked. No maintainer disposition yet.

These semantic checks leave font pinning, reviewed images, stress cases
with overlapping labels, clipping within glyphs and query rendering open.
