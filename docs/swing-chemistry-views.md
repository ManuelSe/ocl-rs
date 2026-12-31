# Swing chemistry views, transfer and selection

[PR 359](https://github.com/Actelion/openchemlib/pull/359) was opened on December 31 for both findings.

These checks run Swing operations on the event dispatch thread with
`-Djava.awt.headless=true`. Both drag and drop actions are explicitly
disabled in the constructors. Drawing uses an ARGB image. The checks use
graph content, membership, orientation and relative bounds independently
of font and pixel details. The checks neither read nor write a system
clipboard. No drag source, drop target, popup menu or file dialog is opened.

## chemistryview-001

`ChemistryClipboardTest` exercises the actual **Copy Molecules** action.
`JChemistryView` constructs its clipboard handler internally. A small
in-memory implementation is compiled from fixed test source in a JUnit
temporary directory with the active JDK. A private class loader defines
that handler and the original bytes of the view and its nested classes.
The chemical model and all other classes are shared with the test JVM.
The two loader identities are checked before any action is sent. The
replacement cannot be found by other tests or placed on the application
classpath. Only the graph at the handoff is observed. No OS serialization
behaviour is inferred.

Two disconnected C=O and C–N pairs require four atoms and two bonds.
The pin hands off only the last pair. Each `copyMolecule` resets the
destination while subsequent coordinate writes still use an offset.
The change appends with `addMolecule` and uses its returned atom indices.
The two horizontal pairs start six coordinate units apart and have length
1.5. A common display transform must retain the 4:1 separation ratio.
Both before and after painting, tests check carbon-13, a map number,
nitrogen charge, bond orders, component count and unchanged source
positions. A three-component series with F, Cl, Br and a wildcard checks
order in both directions. The one-component action is the control.

## chemistryview-002

`ChemistryViewStateTest` covers both view types. With an attached view
and explicit colours, disabling before loading dereferences a missing
depictor. A detached view with no inherited colours also fails on paint.
The proposed change resolves the disabled colour override when painting
and falls back to the current paint background and a contrasting
foreground when necessary. The public bounds accessor documents null
for out-of-range indices. The negative index now follows the same path
as the upper bound.

Controls compare both extrema of two separate molecular bounds with
their union and check replacement by a single graph. A local reaction
transfer is independent of the original. An in-memory reaction template
checks editable and read-only behaviour, fragment-state policy and null
event payloads for multi-structure changes. Listener removal prevents
further delivery. No native flavours are requested.

## structureview-001

`StructureViewTest` supplies two methanol drawings with the same IDCode
and orthogonal 1.5-unit C–O vectors. Their absolute y spans should be
zero and 1.5. Both setter overloads ignore the second coordinate payload
on the pin. Separately, a null or empty IDCode fails to clear a graph
supplied through the constructor or a structure change. The old depictor
survives a change to a null display molecule and a rectangular selection
can then fail. The proposal checks both cache keys, distinguishes an
uncached populated structure from an empty one and invalidates the old
depiction. The drop callback uses the existing change notification path.
Identical requests still suppress duplicate notifications. Consumers can
observe a null depictor until repaint and a new event for coordinate-only
changes.

A separate display structure is checked against the transfer of a labelled
ammonium ion. A fake `IClipboardHandler` checks editability, SMARTS modes,
retention of fragment status and replacement of the displayed graph.
The JavaFX equivalents and native drag callbacks were not
exercised. In particular, the similar IDCode guard in `FXStructureView`
is outside this Swing change.

## Verification

- Java 21 `Evidence` resolved 7 to 27 upstream signatures per test. All
  14 parameterless tests ran through the repository's `Challenge` launcher
  with assertions enabled on pin 8b796f0e twice, release fca222ea,
  PR parent 4a80692d and the combined proposal build on a67524ad.
- The tracked `PIN` branches preserve observations. With corrected
  expectations, eight tests fail on the pristine parent. All three
  isolated changes passed their respective 3, 5 and 6 tests on each
  baseline. The combined build passed all 14 on each. Patches applied
  with zero fuzz and compiled with `javac --release 8`.
- The three exact Java examples were compiled separately and checked
  on each baseline before, individually after and jointly after.
  The combined pin passed 247 existing tests selected by
  `(Drawing.*|AbstractDrawing.*|Depict.*|Markush.*|Reaction.*|GraphConstruction.*|GraphEdit.*|Stereo.*|Editor.*|Coordinate.*|Clipboard.*|Transferable.*)Test`.
  The combined proposal build also passed all 20 corrected
  [headless editor](editor-headless.md) checks.
- The default constructors that register drag and drop, native cursors,
  actual clipboard implementations and theme-specific colours remain
  outside this evidence. These proposed changes await review.
