# View transformations and reaction layouts

[DepictorViewTest](../validation/java/src/test/java/DepictorViewTest.java)
exercises the public Java APIs of
[DepictorTransformation](../upstream/openchemlib/src/main/java/com/actelion/research/chem/DepictorTransformation.java)
and [ExtendedDepictor](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedDepictor.java).
The test records coordinates, text, colors and font size in a headless
drawing context. The fixtures are synthetic coordinate examples. The
two identical components used in the layout test isolate placement
from topology. They carry no implication about reaction feasibility.

## Contracts and independent oracles

A point is mapped to s times its original position plus an offset.
For two transformations, the first offset is scaled by the second
scale before adding the second offset. The inverse divides by the scale
and subtracts the correspondingly scaled offset. A rectangle's extents
are scaled without translation. Only X and Y are changed in a molecule.
The isotope, atom mapping and Z coordinate are checked separately.
A drawing annotation also changes its font size. All targets of
`applyTo` are modified in place. A copied transformation is independent.

For each of 81 rectangles at different origins and sizes, the no-inflation
case uses the smaller of one and the two dimension ratios. Each scaled
origin is clamped to the interval that would keep the full extent in
view. In inflation mode the scale is capped by the target bond length
divided by the input bond length. The rectangle is then centered. The
high-resolution mode represents lengths in units of 1/256. A zero
length field selects the default of 24. The positive finite scale and
non-empty rectangle domain avoids division by zero.

`validateView` returns an incremental transformation, with null for a
no-op. The molecules retain their model coordinates until
`updateCoords` is called. The latter returns the accumulated common
transformation and clears it. A per-component layout cannot in general
be represented by one transformation. Separate checks compare the
drawn endpoints with the stored coordinates and then redraw twice.
Tests use a 10⁻¹⁰ absolute tolerance for double precision geometry and
composition in drawing units. Discrete properties are checked exactly.

The constructor checks cover a single molecule, arrays, a Markush core
and attachment, reactions, and null molecule or reaction arguments.
The original molecule and reaction references are retained. Pseudoatom
lookup explicitly enables R groups. Ordinary fragments are numbered
1, 2, the Markush example A, R1 and the reaction A, P1. An existing
arrow is reused. The reaction layout uses a 24-unit bond and places
the 16-unit catalyst bond above the arrow. The original sizes, 10 and
5, must be unchanged after validation alone. The paint checks separate
the fragment, structure and drawing layers and verify restoration of
the incoming color and font size. Font rasterization, widget behavior
and the typographic appearance of a particular font are outside scope.

## Findings awaiting review

The test constant PIN selects observations on 2026.12.1 at 8b796f0e.
Each of the following was also reproduced on 2026.12.2 and
2026.12.3-SNAPSHOT at 4a80692d. The proposed corrections were tested
independently of the unchanged expectations.

| Finding and test | Observed behavior | Independent expectation and candidate change |
| --- | --- | --- |
| depictview-001, highResolution | With a null viewport the high-resolution flag is ignored. | A 10-unit bond needs scale 2.05 for a 20.5-unit target. Use the same decoding with and without a viewport. |
| depictview-002, repeatedScale | Repeating a 20-unit request on a 1.5-unit bond alternates between 20 and 1.5. A single atom's default length also scales repeatedly. | The median of the displayed lengths already includes the view scale. Count it once and put the single-atom fallback in the same units. |
| depictview-003, centers | A fragment centered at (300, 200) is numbered at (286, 190). Moving the input into negative X gives (313, 190). | Use the centroid of the displayed atoms. Keep fractional coordinates through summation, division and projection. |
| depictview-004, commitLayout | Component offsets are discarded on a coordinate update, catalysts are left behind and a shared molecule can be transformed twice. | Apply the per-component placements. Store the first placement for a shared molecule, retaining the relative transforms of its other occurrences in the depictors. |
| depictview-005, selfComposition | Applying a transformation of scale 2 and offset (3, −5) to itself produces (15, −25). | Sequential application sends the origin to (9, −15). Write the scale last. The reproduction uses a public call with an aliased argument. No internal caller requiring this alias was identified. |
| depictview-006, defaultColors | The deprecated foreground color overload fails on null for either argument. | The earlier implementation at 36aaaf71 delegated to the color overload of AbstractDepictor. That overload documents null defaults. Map omitted colors to the same zero values as the current single-molecule adapter. |

For the layout candidate the returned common transformation can still be
null when local layout positions have been committed. A shared molecule
cannot store two different coordinate sets. Its second placement lives in
the current depictor. Separate instances are needed for independent stored
coordinates. The bound on geometric error does not imply pixel-identical
rendering across platforms.

## Verification

The Maven selector is `-Dtest=DepictorViewTest`. All 13 tests passed on
the pin twice, on the release and snapshot and with the combined changes
on pin and snapshot. Switching to the independent expectations produced
exactly the six listed failures on each original. On the snapshot each
isolated change resolved only its assigned failure. All six standalone
Java 8 examples were exercised in the same original, isolated and combined
configurations. DrawingObjectTest, DepictionTest, ReactionAuditTest and
ReactionFileTest passed all 27 adjacent tests on the unchanged pin and
combined candidate. No tests were skipped.

Two supplemental local sweeps used a Java random seed of 77.

- For one through twelve molecules, twenty sets of lengths per count,
  two view choices and seven successive targets, 2,400 of 3,360 median
  checks missed the target on the snapshot. All passed after the median
  change alone and with all changes combined. Maximum error was
  1.43 × 10⁻¹⁴ drawing units or less.
- For 960 layouts varying aliasing, automatic placement, viewport and
  inflation mode, the two successive coordinate commits produced 1,600
  deviations in 1,920 endpoint comparisons. All passed the 10⁻⁹ tolerance
  after the layout change alone and with all changes combined. Maximum
  error was 1.14 × 10⁻¹³ drawing units or less.

The repeated length targets were 20, 20, 15, 30, 30, 10 and 40. The
layout sweep used two catalysts and compared the entire set of displayed
bond endpoints each time. These sweeps supplement the committed examples.
