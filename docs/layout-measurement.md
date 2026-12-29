# Measuring headless chemistry panels

[HeadlessLayoutTest](../validation/java/src/test/java/HeadlessLayoutTest.java)
uses the atom and bond query builders on the Swing event thread.
The host substitutes a panel for the top-level dialog, retaining the real
Swing controls, positive-track scaling and coordinate syntax used by
SwingDialog. The 25-row bond form, 35-row atom form and 39-row atom form
with reaction hints are checked at preferred width, after widening and
after shrinking back. Controls must occupy positive, disjoint rectangles
inside the content area, including the last row of choices. Query
identity, isotope and fragment state are checked after layout. These
checks do not display a top-level window or apply an edit.

JProgressPanel exercises the same layout manager with and without a
cancel button. The label spans three rows, absorbs the extra width and
leaves the progress bar centered. A 20,000-unit task is scaled to
10,000 display steps. An absolute update to 8,000 plus a relative
increment of 2,000 must show half completion. Other checks cover an
indeterminate task, a real cancel-button action, cancellation reset and
status messages. The modal error path and asynchronous coalescing are
outside the evidence.

The independent grid checks use known dimensions. For example, 190
units minus five two-unit gaps and columns of 20, 30 and 10 leaves
120. The quarter-width column takes 30 and two fill columns take 45
each. A track explicitly sized to a preferred dimension retains that
request even during minimum layout measurement. Other cases cover
invalidation, row and column edits, alignments, orientation, diagnostic
entries, span movement and malformed constraints.

## verticalflow-001 · Lost positions in a vertical strip

[VerticalPanelTest](../validation/java/src/test/java/VerticalPanelTest.java)
uses four 15 × 15 controls, four-unit gaps and insets of six vertically
and four horizontally. The preferred height is 60 + 20 + 12 = 92.
The top edge is 6 + 4 = 10 and each following control starts 19 units
lower. The original code adds the first gap twice when the top inset is
nonzero, then compares a container position with a height from which
both insets have already been removed.

| At preferred size | Java observation | Independent expectation |
| --- | --- | --- |
| First button | (8, 14) | (8, 10) |
| Second button | (8, 33) | (8, 29) |
| Third button | (8, 52) | (8, 48) |
| Final button | (0, 0) | (8, 67) |

The proposed change uses the remaining width and height for alignment,
applies the margins once and updates all visible positions. When there
is too little height, the stack starts at its top margin and continues
past the available bounds. Parent clipping can still hide overflowing
controls. The original loop can leave them at stale positions.

The [vertical layout sweep](../validation/differential/VerticalLayoutSweep.java)
combines three alignments per axis with horizontal fill, gaps, asymmetric
insets, extra space and one hidden control. It checks each measured size
and every visible rectangle against a direct sum of the dimensions.

```sh
java -Djava.awt.headless=true -cp "$OCL_JAR" validation/differential/VerticalLayoutSweep.java
```

The original matched 96 of 288 combinations. All 288 matched after the
patch, preserving the 96 previously matching cases. These deliberately
balanced inputs do not estimate prevalence.

## Verification and scope

The ten parameterless tests passed on the pin 8b796f0e twice and once on
fca222ea, parent 4a80692d and union40 on 80ffdd15f. Evidence mapped 96
signatures including 82 previously unmapped. The four vertical tests
were checked both ways on each build. Exactly three rejected the
corrected bounds on unchanged code and the old observations on patched
code. The hidden-control case passed unchanged. The draft example and
layout sweep were run separately on each build before and after patching.

An additional local check used JBrowseButtons in vertical mode.
The jars lack toLast and toNext artwork. In a temporary classpath directory
the bundled closeButton PNG was aliased under those two names at both
resolutions. With an empty border of (6, 4, 6, 4) the four controls showed
the positions above. Without the border both builds produced x = 4 and
y = 4, 23, 42, 61. No icon assets are included in the tests or fix.
With the same aliases, a direct listener probe dispatched Right,
Shift+Right, Shift release and plain Right. The commands were next,
last, last. The Shift flag was still set. The keyboard path remains a
separate observation pending an application-level check with its own
resources.

Two unused bundled layout paths were probed separately on the pin and
union40. A SingleFiledLayout row of two controls with minimum width
eight and gap five returned minimum width −5. The BOTTOM setting left
a 20-unit control at y = 0 in a 60-unit row. TableLayout's diagnostic
overlap list missed a crossing of spans (0,1)–(2,1) and (1,0)–(1,2).
The query editor checks therefore compare actual rectangles as well.
No OCL callers of those particular diagnostic or single-file layout
paths were found. These observations are outside the OCL draft.
