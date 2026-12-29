# Independent headless editor and view review

The **S3-A** diagnosis is supported for both proposals. A combined
structure can lose a specified stereocenter or entire components.
The original editor proposal also introduced an inversion and should
be withheld. The following results distinguish that revision from the
replacement. No approval is inferred from passing the checks.

## Chemical controls

`ReviewEditor` constructs the graphs atom by atom. Each atom has a unique
map number. The checks match elements, isotopes, charge, mapping mode,
connectivity and bond orders by map number. They calculate CIP on separate
copies with all helpers invalidated. Equivalent choices of wedge are allowed.

- The carbon-13 center is bonded to Br, Cl, F and a positively charged
  nitrogen in descending priority order. In screen coordinates, Br to
  the right on an up wedge, Cl below, F left and N above give R. Mirroring
  x or turning over the wedge gives S. Doing both gives R. The plain
  center must remain unspecified. In the accompanying fluorochloroethene,
  F and Cl on the same side give Z and opposite sides give E. Chlorine-37
  as a chloride ion completes the mixture.
- The three wedge states, two orientations and both component orders are
  crossed with fresh, neighbour, simple ring, ring, parity, CIP, simple
  symmetry and stereoheterotopic symmetry preparation. The 96 mixtures
  are painted twice in the editor. The view is copied both before and
  after painting, giving 192 cases.
- For a second center the first atom entered is H, D or T, followed by
  C, Br, Cl and F. The same priority order applies with hydrogen last.
  Each input preparation is tested with and without CIP preparation of
  the combined editor graph, or before and after painting the view.
  Each of these 48 checks also compares the four substituent vectors
  after translation and uniform positive scaling. Tolerance 1e−7 drawing
  units covers floating-point arithmetic on a 640 by 360 canvas.
- Three single-molecule controls exercise the unaffected paths. Three
  further view cases exercise disabling before loading, detached colours
  and negative bounds, followed by repaint and copy when possible.

## editorstereo-001

The individual fragment retains R while the combined molecule can lose
it. Neighbour calculation moves simple hydrogen to the end. With H first
and a separate chloride last, the retained fragment swaps H with F,
whereas the combined molecule can swap H with chloride. Copying coordinates
by ordinal number then assigns a different atom's position. A fresh
R center was read back as unspecified on the parent. Recomputing parities
alone assigned **S** to those exchanged positions. This happened in the
isolated proposal and the integration build. Precomputing combined CIP
can preserve R yet move H to the spectator position. The vector check
detects this independently of the stereochemical label.

| Build | Assertions off, failures / 147 | Assertions on, failures / 147 |
| --- | --- | --- |
| Pin and draft parent | 52 | 144 |
| Original editor head and original integration | 9 | 9 |
| Revised editor only and revised integration | 0 | 0 |

Each case records the first failed check. The original 52 consist of
32 lost mixture centers, 12 lost H/D/T center assignments and eight H
position failures. With assertions on, all 144 fragment cases instead
fail the precondition in `setStereoBondsFromParity`. The original proposal's
nine failures are one inverted center and eight position failures.

The replacement follows fragment membership through hydrogen reordering
and applies the actual depiction transforms to the original merged
atoms at initial layout. It refreshes parity after coordinate changes.
This avoids early preparation of caller-owned molecules. The later
coordinate invention path still uses the newly extracted fragments.
The active reaction mapper calls `analyzeFragmentMembership` before
copying back map numbers. The old mapping loops near lines 2290–2350
are commented out. Interactive remapping was not exercised.

The replacement patch was checked separately in Java 8 source mode.
Its SHA-256 is `c999b87f519c6886f0595371b73e172d9e3b74135723b53f15ea1612b56fd006`.
A three-way merge against the integration source with the original
editor patch removed matched the independently assembled source.
All 22 tests in the four editor JUnit classes passed on each revised
build under both assertion settings, using the appropriate expectations
for unrelated editor proposals. Two additional methods now in the main
EditorStereoTest exercise the following cases.

- 72 layouts combine H, D and T, wedge to Br or hydrogen, hydroxyl in
  a separate component, both component orders, initial merged CIP on
  or off, and fragment, reaction or Markush input. Mapped positions
  are compared directly with the retained graphs.
- 16 query layouts vary hydrogen protection on the individual and
  combined graphs independently, wedge endpoint and order. Unprotected
  ordinary H can become a query constraint as documented. The same
  counts and query flags were observed on the parent with assertions
  off. Protected and wedged hydrogens are retained. The tests check
  reference identity, pre-paint atom counts and mapped positions,
  including hydrogen vectors when only the merged graph retains H.

The revised draft example gave false with assertions off and a parity
assertion with them on before correction, false under both settings on
the original draft and true under both on the proposed replacement.

## chemistryview-group-001

All 240 multi-component copies failed the graph size check on the pin
and parent. The three lifecycle cases independently failed at disabling,
painting and a negative index. The three single-molecule controls passed.
All 246 cases passed on the isolated proposal and integration under both
assertion settings. The controls verify the graph passed to the handler.
No conclusions are drawn about native serialization, appearance on a
particular desktop or edits after the handoff.

## Standalone reproduction

Use JDK 21 and Bash. Set PIN, BASE and UNION to absolute paths of local
OCL JARs at 8b796f0e, 4a80692d and 730e39745ea1be098eea265c963be898d8d50734.
PARENT is a local checkout with the two original commits available.
REVISED and INTEGRATED are the Java class directories of the replacement
alone and its merge with the other proposals. Each is compiled against
its corresponding JAR. These are review artifacts. The original commits
remain independently runnable without them.

The handler template is compiled into a private directory for these
processes only. The action runs inside the test handler's `capture`
method. Missing that method fails before dispatch. No OS clipboard,
drag source, drop target, window, or native dialog is used. Swing work
runs on the event dispatch thread. The driver reports every case group
and exits nonzero for any failed contract, as expected on the affected
builds. These are standalone checks outside default JUnit coverage.

```bash
d=$(mktemp -d)
v=validation/differential
cp "$v/ClipboardHandler.java.in" "$d/ClipboardHandler.java"
javac -proc:none -cp "$BASE" -d "$d" "$d/ClipboardHandler.java" "$v/ReviewEditor.java"
overlay() {
  mkdir "$d/$1"
  git -C "$PARENT" archive "$2" $(git -C "$PARENT" diff --name-only "$2^" "$2") |
    tar -C "$d/$1" -xf -
  javac --release 8 -proc:none -cp "$BASE" -d "$d/$1" $(find "$d/$1/src" -name '*.java')
}
overlay editor 30b7e3a7af626fbceb3dc50b73fd1db51ee2b9e4
overlay view f562838be2ba2ab9b73a25c7226ed11c1135b337
probe() {
  java -Xmx256m -XX:ActiveProcessorCount=2 -Djava.awt.headless=true "$1" \
    -cp "$d:$2" ReviewEditor "$3"
}
for mode in -ea -da; do
  for task in editor view; do
    for cp in "$PIN" "$BASE" "$d/$task:$BASE" "$UNION"; do
      probe "$mode" "$cp" "$task"
    done
  done
  probe "$mode" "$REVISED:$BASE" editor
  probe "$mode" "$INTEGRATED:$UNION" editor
done
```

## Revision for review

Revision `fa6df2493a223a89fa4500b956d007e8a939a4c6` supersedes
`30b7e3a7`. Use the replacement source for REVISED and its merged
classes for INTEGRATED. The [combined tree](review-groups.md)
passed the portable suite with both additional methods. Both fail at
the mapped position checks on the pin when correction is required.

## Clearing the editor while a layout is pending

[EditorPendingTest](../validation/java/src/test/java/EditorPendingTest.java)
loads ethane and ethene as separate sides of a reaction, then calls
`clearAll()` before the first paint. After painting, the combined molecule
contains zero atoms. The reaction still reports both participants. Undo
and repaint produce a single four-atom reactant and no product. Painting
once before clearing avoids both symptoms. The fragment-only case also
returns two stale fragments and merges them on undo.

The role expectation follows from the supplied participants. Ethane has a
single bond and ethene a double bond. Their initial coordinates can overlap
because each has its own coordinate system. The two structures have no
assigned positions relative to the arrow until layout. The original
reaction and bond orders must survive undo regardless of repaint timing.

The pin, release 2026.12.2 and parent 4a80692d agree. The assertion-enabled
JUnit checks use the existing `EditorUndoTest` parity preparation to isolate
this behavior. An independent Java 8 example used an ordinary editor and
the default disabled assertions. Its printed counts were 0 atoms and 2
participants after clear, then 1 reactant and 0 products after undo.
With the pending-layout correction alone and with all four changes, the
counts were 0 and 0, then 1 and 1. Suggested severity and confidence are
S2-B. The inconsistent public readings are reproducible. The frequency of
calls during this interval is unknown.

### Why the fixes interact

`GenericEditorArea.update` retains the higher priority request. Clearing
the molecule requests a redraw, leaving a pending fragment layout in
place. The next paint skips fragment analysis and uses the old fragments.
After undo the overlapping coordinates cause them to be grouped together.

The state draft also cancels a pending layout when undoing a paste.
That cancellation works when the snapshot is an already painted reaction.
It introduces a regression if load, clear and undo all occur before the
first paint. With just the stereo and drawing fixes, the product remains
on its own side in that sequence. Adding the state draft loses the product
in all 36 variants. `undoBeforeFirstPaint` guards this formerly passing path.

The supplement saves the pending fragments, their atom membership and the
reactant count when clearing. It resets the live layout and replays the
saved layout on undo. This costs two copies of the fragments across clear
and undo in that interval. Later snapshots discard the pending state. The
stereo and state edits also meet at the fragment initialization in
`setReaction`. Keeping these edits together with protection of the default
arrow allows the complete undo path to be reviewed and tested together.

### Cross-checks

[EditorLayoutSequences](../validation/differential/EditorLayoutSequences.java)
uses a real offscreen drawing context on the Swing event thread, with a
synthetic clipboard and no native window. Each build runs six sequences
across 36 inputs. The sequences are load, clear after painting, clear before
painting, clear and undo before painting, paste with repaint and paste with
immediate undo. The inputs cross H or D entered first, both wedge directions
or no wedge, three helper levels on each input and optional CIP calculation
on the combined structure.

With Br to the right on an up wedge, Cl below, F left and H or D above,
the priority order Br, Cl, F, hydrogen gives R in screen coordinates.
The opposite wedge on the product gives S. Both directions are reversed
together. The plain pair must stay unspecified. Fresh copies with invalidated
helpers are checked after two paints. Map numbers, isotope, mapping mode,
connectivity, arrow sides and all substituent vectors are checked on
the individual structures and the combined graph. The 1e−7 drawing-unit
tolerance is the one used in the original editor checks. Protected text
must survive undo. A delete click must leave the same protected arrow
in the list before repaint could replace it.

All 16 subsets of fa6df249, 4d564e96, 6c1589c6 and the pending-layout
supplement were tested on 4a80692d. The first three combined matched
`GenericEditorArea` and `DrawingObjectList` in tree f7e808f6 byte for byte.
Counts below are failed workflows out of 216. Only the first failure per
workflow is counted. On the original with assertions enabled, the existing
parity precondition can mask later failures.

| Build | Assertions on | Assertions off |
| --- | ---: | ---: |
| Pin, release or parent | 216 | 216 |
| Stereo and drawing only | 144 | 144 |
| All three original drafts or f7e808f6 | 72 | 72 |
| All four except stereo | 216 | 108 |
| All four except state | 108 | 108 |
| All four except drawing | 216 | 216 |
| All four together or f7e808f6 with supplement | 0 | 0 |

The 72 failures split evenly between stale fragments and the new immediate
undo regression. The four focused JUnit cases passed with pinned expectations
on the original builds and with candidate expectations on the supplement
alone and both complete builds. The latter two and the pin also passed
the 17 existing state, undo and stereo tests. Native event dispatch timing,
platform clipboards and multi-level history were outside this review.

Set `JAR` to the build under test. Add `observe` after the class name to
record expected failures on historical builds. A strict run exits nonzero
if any sequence fails.

```sh
classes=$(mktemp -d)
javac -proc:none -cp "$JAR" -d "$classes" validation/differential/EditorLayoutSequences.java
for flag in -ea -da; do
  java "$flag" -Xmx192m -Djava.awt.headless=true -cp "$classes:$JAR" EditorLayoutSequences
done
```
