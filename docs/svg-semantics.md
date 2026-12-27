# SVG geometry, query labels and event targets

[SvgSemanticsTest](../validation/java/src/test/java/SvgSemanticsTest.java)
uses original molecular drawings and compares XML structure, transformed
geometry and query behaviour in headless Java. See also the
[highlight contrast test](depiction.md) and [view transforms](depictor-views.md).
Run `python3 scripts/project.py test-java` after registration.

## Independent checks

- A horizontal unit C–C bond drawn at length 44 in a 240 × 180 frame
  has centres at (98, 90) and (142, 90). The legacy SVG contains one
  transparent event line and two transparent event circles even for
  double and triple bonds. Turning off legacy mode leaves one, two or
  three visible strokes respectively. Integer endpoints and hit targets
  are checked directly. Model coordinates must be unchanged.
- In difluoroethene, take the signed cross product of the central bond
  with each vector to F. Opposite signs mean E and matching signs mean Z.
  Check these signs after projection, with and without visible CIP text.
  Hiding the label must preserve the geometry. Atom annotations following
  charge must survive XML parsing. No glyph pixel or font family is asserted.
- At 40 drawing units, a 0.1 stroke factor gives a width of four.
  Spacing factors 0.1 and 0.2 put the outer strokes four and eight
  units from a triple bond's axis. A text factor of 0.5 gives size 20.
  An isolated test restores the three global defaults in a finally block.
- The charge exclusions on oxygen are checked against hydroxide, water
  and hydronium. The nitrogen H exclusions use trimethylamine,
  dimethylamine, methylamine and ammonia in order of increasing H count.
  The allowed set is the complement of the exclusion bits. SSSearcher
  is checked against these independent sets for every nontrivial mask.
  The SVG must show the expected label or a marker. Requesting markers
  for all features gives one per queried atom, including labelled cases.

## Atom query masks

For the carbon queries every expected matching index is specified from
the SMILES traversal and checked by rigorous substructure search.
Methane, ethene, hydrogen cyanide and allene distinguish zero, one and
two pi electrons. Methane through neopentane cover zero through four
non-hydrogen neighbours. Ethane and methane with one through four F
substituents distinguish electronegative neighbours from total degree.
Ethane, cyclopropane, bicyclo[1.1.0]butane and spiro[2.2]pentane give
acyclic carbons and atoms with two, three or four incident ring bonds.
For example, the bridgeheads at positions 0 and 2 of `C12CC1C2` have
three ring bonds while atoms 1 and 3 have two. The central carbon of
`C12(CC1)CC2` has four.

| Constraint | Nontrivial masks | Short label | No label or default marker at pin |
| --- | ---: | ---: | ---: |
| Charge | 6 | 3 | 3 |
| Hydrogen count | 14 | 9 | 5 |
| Pi electrons | 6 | 4 | 2 |
| Non-hydrogen neighbours | 30 | 11 | 19 |
| Electronegative neighbours | 30 | 14 | 16 |
| Ring bonds | 14 | 6 | 8 |
| **Total** | **100** | **47** | **53** |

Each family with k categories gives 2^k − 2 nontrivial masks. The
unrestricted and empty match sets are excluded from that count. Label
expectations use the compact forms already supported by OCL. The
independent requirement is a visible indication for an active constraint
without a short label. A marker conveys the presence of a restriction,
without specifying the exact allowed counts.

## Observations and candidate changes

| Draft | Observation at the pin | Correction under review |
| --- | --- | --- |
| svg-001 | Serializing twice duplicates event IDs or produces a stray closing group tag. | Append final markup to a separate buffer. Switching modes after a read leaves the painting intact. |
| svg-002 | Creating another instance changes the first drawing's generated ID and separates its event prefix from the root. | Allocate and retain the ID at construction. Explicit IDs remain under caller control. |
| svg-003 | Supplementary characters are narrowed and the low surrogate is copied a second time. The XML is malformed. | Preserve each valid UTF-16 unit while escaping XML delimiters. No repair of initially malformed strings is implied. |
| svg-004 | A 32-unit bond requests a 1.92-unit stroke and gets 1.0. | Divide in floating point after rounding to hundredths. Retain the one-unit minimum. |
| svg-005 | A shifted rectangle translates all atoms but the viewBox starts at zero. The whole molecule can fall outside it. | Carry the origin into the SVG. Check all four sign combinations of the offsets. |
| svg-006 | Direct transformation works on unlabelled carbons. With N, O or Cl, measuring the label dereferences a missing graphics context. | Measure with a font render context independent of view validation. |
| depiction-002 | Opaque atom backgrounds cross the frame despite being configured before validation. | Include each visible radius in the bounds, accounting for the wider generic fade. Empty and transparent highlights leave the fit unchanged. |
| depiction-003 | Fifty-three masks across six families lack both a short label and the orange query marker. One example is `[O;!H1]`. | Share the short label checks with the marker logic and fall back to one marker if a constraint lacks a label. |

The highlight test uses a 60 × 40 frame. For two equal radii of r bond
lengths, two 0.1-unit margins and one horizontal bond, the fitted length
is 60 / (1.2 + 2r). Width is limiting for every tested radius. SVG uses
0.5 by default and 0.6 times a custom radius. GenericDepictor uses 0.6
and 0.75 respectively. The comparison tolerance is 1e-10 drawing units
for the unrounded transformation. The rendered SVG circles must also
fit the frame after integer conversion. Colours are supplied before
validation. Changing colours afterwards requires another fit.

## Verification and limits

The 16 committed tests record the pin's behaviour. Both expectation
sets were run unchanged, with each isolated change and with all eight
combined on 8b796f0e, 2026.12.2 (fca222ea) and snapshot 4a80692d.
All 60 runs had the predicted pass and failure sets. Reverse application
produced identical sources. All 72 standalone Java example runs matched.
The focused JaCoCo 0.8.13 run covered 103/123 SVGDepictor lines and 22/24
branches, and 780/1551 lines and 508/1086 branches in AbstractDepictor.
The earlier depiction and raster panels plus this suite passed
25/25 on each combined build and on the merged187 integration. The
highlight contrast expectation for depiction-001 was selected by version.

For svg-001 and svg-006 separately, first renders of 15 structures in
both modes at five scales were byte-identical to each corresponding
parent on all three builds. After eight workers constructed 8,000
unnamed drawings, reading IDs yielded one distinct value on each parent
and 8,000 after svg-002. Four local SVG pairs were rendered through
librsvg 2.58 for visual review of stroke thickness, clipping, highlights
and the SMARTS marker. These previews are supplemental evidence.

For depiction-003 a separate comparison used the 100 single-family
masks plus 200 mixed masks generated with seed 206. On each of the
three builds exactly 53 individual and 158 mixed inputs gained one
marker. Removing that one SVG circle produced the original bytes in
every changed case. With forced highlights all 300 outputs were
byte-identical. The earlier charge and H proposal alone failed the
additional carbon query checks. The SMARTS preview remained unchanged.

The panel addresses repeated serialization of a single painting,
positive integral viewport dimensions and explicit transforms. Repeated
painting into a shared buffer, a null viewport and arbitrary viewBox
sizes are outside scope. The six families were checked on the selected
targets through four non-hydrogen neighbours. Higher coordinations and
the search semantics of arbitrary cross-family combinations remain open.
