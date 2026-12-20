# Headless Java2D depiction

[DrawPanelTest](../validation/java/src/test/java/DrawPanelTest.java)
extends the [initial checks](depiction.md) on 8b796f0e. It renders 21
images per run using the real Depictor2D drawing primitives. A subclass
records the pixels changed by individual glyph and polygon calls. All
fixtures are synthetic SMILES. Each image has a white 384 × 288 canvas,
a 320 × 224 viewport with blank borders, maximum average bond length
64 pixels and antialiasing disabled for both text and shapes.

## Reproduce

After setup run the portable suite with the JDK logical SansSerif face.
The second invocation specifies an installed physical font using
MAVEN_ARGS so that forked JVMs receive the setting.

```sh
MAVEN_ARGS=-Djava.awt.headless=true python3 scripts/project.py test-java
MAVEN_ARGS="-Djava.awt.headless=true -Docl.test.font=/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf" python3 scripts/project.py test-java
```

The physical run reads DejaVu Sans from the supplied file and requires
SHA-256 `ae7b7855e115a5966d8b1b3f80f254ccc117ec86f9965e202ee2940453837280`
before constructing the font from those same bytes. Missing or changed
files fail that invocation. No font file is redistributed. The logical
face can vary by host, so record the selected invocation when comparing
results. Neither mode compares pixels across different machines.

## Predictions and controls

* Carbon-13 methanol needs C, O, 13, two H labels and a subscript 3.
  Check actual changed-pixel bounds for the mass above and left of the
  carbon and the count below. Suppressing implicit hydrogen must leave
  13, C and O and change the image.
* In I[C@](Br)(Cl)F the SMILES order lists the ligands by decreasing
  priority. The @ drawing therefore requires S, and @@ requires R.
  The existing layout selects a filled wedge for S and more individual
  strokes for R. Require polygon ink on the S drawing. Images must
  remain distinguishable after CIP labels are suppressed.
* Move the viewport by (16, 24) pixels for methanol with carbon-13,
  both stereoisomers, acetate and benzene. Check transformed atom centers
  within 1e−10 pixel for floating-point translation and compare every
  pixel in the overlapping crops exactly.
* Highlight the oxygen of methanol in green at alpha 0, 85, 170 and
  255. Blending over white gives RGB (255−alpha, 255, 255−alpha).
  Fully transparent output must equal an unmarked image. With custom
  radius 1, the implementation uses 0.6 times the bond length. Require
  more than half the disk to retain the computed color, allowing for
  bond and label ink. Allow two pixels for rasterization at the edge.
  This checks oxygen ink separately from the carbon issue in PR 194.

All four methods passed twice in each font mode on the pin and once in
each mode on 45b1a43f with JDK 21 in isolated headless JUnit runs.
No methods were skipped. In a scratch copy omitting isotope and polygon
ink, forcing opaque highlighting and shifting the second viewport by an
extra pixel, all four failed. The one-pixel perturbation alone failed
only the translation test. Bounds and metamorphic comparisons cannot
establish overall visual quality. Reviewed image references, dense
annotations and cross-platform renderer comparisons remain open.

All 316 methods passed in the integrated physical-font run. The Surefire
report recorded both properties. Setting JAVA_TOOL_OPTIONS instead added
a diagnostic to the toolchain version output and interrupted preflight.
The Maven argument above avoids changing toolchain identification.

The integrated run at 735296d passed all 325 tests with the same
headless and physical font arguments. The historical regression and
104-stream ensemble replay also passed on the same checkout.

At a88a891 all 330 tests passed under OpenJDK 21 with the physical
font. Both properties were verified in every Surefire suite report.
