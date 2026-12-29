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
