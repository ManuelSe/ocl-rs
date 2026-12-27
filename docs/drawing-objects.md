# Drawing objects and reaction annotations

[DrawingObjectTest](../validation/java/src/test/java/DrawingObjectTest.java)
exercises the Java 2026.12.1 drawing model in a headless process. It covers
[AbstractDrawingObject](../upstream/openchemlib/src/main/java/com/actelion/research/chem/AbstractDrawingObject.java),
[DrawingObjectFactory](../upstream/openchemlib/src/main/java/com/actelion/research/chem/DrawingObjectFactory.java),
[DrawingObjectList](../upstream/openchemlib/src/main/java/com/actelion/research/chem/DrawingObjectList.java),
[TextDrawingObject](../upstream/openchemlib/src/main/java/com/actelion/research/chem/TextDrawingObject.java)
and [ReactionArrow](../upstream/openchemlib/src/main/java/com/actelion/research/chem/reaction/ReactionArrow.java).
No external drawing files or installed font measurements are used as expected data.

## Independent checks

- The base point envelope is the smallest axis-aligned rectangle containing
  three known points. Permuting the input cannot change the extrema.
  Both shipped subclasses override this method, so a minimal test subclass
  exercises the inherited implementation. A null point array yields no bounds.
- Product-side classification is compared against the sign of the dot
  product of the arrow vector and displacement from its midpoint. All
  80 nonzero directions on a nine-by-nine integer grid are tested at 81
  locations each. Points on the dividing line are excluded because no
  tie convention is documented.
- Editor translations use the displacement from the initial mouse position,
  including repeated updates. Dragging an endpoint, clearing a highlight
  and dragging the entire arrow have different effects. Quarter and half
  turns check pivot, direction, extent and text size. The length oracle
  uses the Euclidean norm and exact dyadic fractions or a float tolerance
  of 10⁻⁶ drawing units. The bounds checks allow for trigonometric roundoff.
- A recording draw context assigns each character an advance equal to the
  selected font size. This makes the expected width independent of platform
  fonts. Multiline height uses the existing single-precision line spacing
  with a 10⁻⁶ unit tolerance. A translated arrow shaft, arrow tip, endpoint
  highlights and a cleared selection are checked independently of rasterization.
- Literal descriptors cover the leading space on each attribute, omission of
  default size and style, text escapes and the final linefeed for each list
  entry. Unknown types and incomplete envelopes return null from the factory.
  Null and empty list inputs yield empty lists. The test uses the writer's
  line endings. General XML, arbitrary malformed records and cross-platform
  newline conversion remain outside the contract.
- Both list and reaction copies own their drawing objects. Moving or
  deselecting a copy leaves the original unchanged. Undo is exercised via
  the editor's own save and restore path. Rendering callbacks and mouse
  presses are tested without starting an interactive window.

## Reproduced differences

The five observations below were reproduced on 2026.12.1 at 8b796f0e,
2026.12.2 and 2026.12.3-SNAPSHOT at 4a80692d. The test constant PIN
selects observations on the unchanged library. Each corrected expectation
was run separately against the unchanged and candidate classes. The
candidate changes are pending review.

| Finding and test | Unchanged observation | Independent expectation and proposed correction |
| --- | --- | --- |
| drawing-001, descriptors | An extra quote precedes NaOH. The label loses position, size and style. All arrow coordinates become zero. A linefeed becomes NUL. | A saved drawing should retain its fields. Skip the attribute delimiters, read double coordinates and decode hexadecimal escapes. Escape quotes, carriage returns and the reaction separator when writing labels. |
| drawing-002, fractionalLength | The length of (0.375, 0.5) is reported as zero. A 50,000-unit horizontal arrow returns NaN. | The lengths are 0.625 and 50,000. Compute the distance before converting to float. |
| drawing-003, scaledBounds | Width depends on a previously selected font and the selectable width is scaled twice. | Select the label font for layout. Use the measured display width once, transforming the origin and height. Layout changes the context font, as drawing the label does. |
| drawing-004, protection | The Delete tool removes an arrow marked as protected. An undo copy also loses protection. | Filter deletion independently of the optional type filter. Preserve the flag during list copying. An unprotected arrow must still be removable. |
| drawing-005, serializedArrow | Java deserialization leaves both points absent and reading the length throws NullPointerException. | A serialized 3–4–5 arrow must retain its endpoints, selection and deletion flags. These fields belong to a non-serializable superclass and must be stored by the arrow. |

The descriptor checks exercise both factories and the reaction encoder
with hydrogenation of ethene, palladium and a drawing label. The US and
German formatting locales are exercised before restoring the original format locale. Font size
retains the existing four-decimal wire precision. Legacy unescaped quotes
and reaction separators can be ambiguous. Older Java object streams
contain no coordinates. The proposed reader uses the origin when points
are absent and preserves the original serial version ID. An old reader
still cannot restore points. The stream test is limited to reaction arrows.

## Verification

The Maven selector is `-Dtest=DrawingObjectTest`. All 11 tests passed on
the pin twice, the release and the snapshot. On each unchanged build
the candidate expectations failed in exactly the five rows above. Each
isolated snapshot correction resolved only its own row. All 11 passed
with the five changes combined on the pin and snapshot. DepictionTest,
ReactionAuditTest and ReactionFileTest passed all 16 adjacent checks on
both the pin and the combined candidate. No checks were skipped.

Additional local checks ran all five standalone Java 8 reproductions
and read an old serialized arrow followed by another object. A separate
seed-72 sweep of 15,000 label and arrow pairs covered US, German and
Egyptian Arabic formats, punctuation, control characters, Unicode and
fractional coordinates. All fields survived on the isolated descriptor
candidate and on the combined snapshot. These exploratory runs supplement
the committed regression cases.
