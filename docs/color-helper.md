# Color adjustment and atom highlight controls

The three headless tests separate pinned Java observations from proposed
behavior. No window, native clipboard, drag source or JavaFX runtime is used.
The new highlight probes capture scalar drawing arguments with no image files.

## colorhelper-001

`BrightnessTest` covers all 13 public static overloads. The reference level is
`(299R + 587G + 114B) / 255000` for byte channels. The weights sum to one,
so an equal-channel gray represents that level to half a byte step after
rounding. The additional 0.000001 allowance covers single precision.
Six nonblack colors at 33 targets include primary colors, near-black,
white and asymmetric saturation. The tests retain the distinct rounding
rules of AWT and packed interpolation and darkening. RGB interpolation
drops alpha, while brightening and darkening retain it.

- For black at five alpha levels and 257 normalized targets the pin keeps
  RGB zero. Its guard against division by zero discards the target.
  Black on black also stays unchanged even though the selected brightness
  difference is 0.30. The proposal chooses neutral gray, yielding
  `#4d4d4d` for opaque black on black. A black editor selection exercises
  the lasso path for either theme. The FX structure view requests contrast
  for its black default foreground, as confirmed by source inspection.
- A factor of 255/256 is strictly below one. The minimum channel becomes
  256. On black, AWT rejects it and packed `0x40000000` becomes
  `0x41010100`. Clipping to 255 agrees with the existing nonzero
  channel path and preserves alpha. This is a public API edge case.
  Bundled view factors inspected were well below that threshold.

## highlightmix-001

`HighlightMixTest` uses two horizontal C–C bonds of length 20.
The default radial extent is 12 in the implementation, although the
comment says half a bond. The test characterizes that extent without
proposing any change to it. With vertical separation 6, the midpoint
receives weights 3/4 and 3/4. The RGB weighted mean of two white samples
must be white. The pin divides the mean by 1.5 again, returning
`#aaaaaa`. The proposal caps only the opacity. Reversed red and blue
inputs, 2:1 weights, weights totaling 1 and 1/2 and fully transparent
inputs distinguish this effect from the radial falloff. A 127/255
black overlay on white records gray 127 after float truncation.

When a radius truncates to zero, the center weight is undefined.
A valid red contribution of 3/5 can disappear at that location. The
proposal skips zero-sized circles, retaining the neighboring sample.

In the separate uniform disk path, white at alpha 1/255 on `#2f4ff8`
rounds to `#3050f8`. That is the default nitrogen label color.
The pin computes contrast against white and emits identical disk and
label colors. The proposal uses the blend and yields `#070c24` for N.
Five gray backgrounds at five partial opacities check equivalence with
opaque disks of the same effective RGB. A short mask ignored by the
drawing path is also ignored for contrast. Transparent and opaque
controls remain unchanged. This uses a single atom's nominal background.
It cannot predict the actual gradient at each glyph or nearby overlapping
highlights. No claim about human color perception is made.

## State and verification

`PaletteModelTest` runs on the Swing event thread in isolation. It checks
query removal and listener count on charged nitrogen-15, a disabled
double click, selected item text and renderer color, and gradient endpoints.
The static header theme is restored in a finally block.

- All 15 parameterless tests passed via `Challenge` with assertions enabled
  on pin 8b796f0e twice, release fca222ea, proposal parent 4a80692d and
  combined proposal build union25 on f161e104. `Evidence` mapped 56
  distinct signatures across the tests.
- Proposed expectations failed seven tests on the pristine parent.
  The two patches applied with zero fuzz and compiled via
  `javac --release 8`. Each passed its six focused checks in isolation
  on all four builds. Together they passed all 15 on each. The three
  example programs were checked before, individually after and jointly
  after on all four builds.
- The combined pin passed 102 prior tests selected by
  `(Drawing.*|AbstractDrawing.*|Depict.*|ChemistryView.*|StructureView.*|Editor.*|DrawPanel.*|Coordinate.*)Test`.
  The combined union25 build passed 14 corrected Swing view checks and
  20 editor checks. Both proposals await review.
