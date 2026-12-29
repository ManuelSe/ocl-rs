# Chemistry view copy and empty-state review

This review extends the [Swing chemistry view evidence](swing-chemistry-views.md)
for the two members of chemistryview-group-001. The S3 impact is supported
by loss of an entire molecular component in chemistryview-001. The empty
view failure in chemistryview-002 is separate and keeps its own rating.
The tests establish no frequency estimate or reviewer approval.

## A charged pair across five formats

[ClipboardHandler.java.in](../validation/regression/view/ClipboardHandler.java.in)
is an isolated, headless test entry point. It receives the output of the
public **Copy Molecules** action and builds the same `MoleculeTransferable`
used by the Java fallback. The production clipboard handler, native code,
system clipboard and drag-and-drop initialization are all excluded.
The menu attaches this action when copying is enabled and at least one
molecule is present. For safety the test dispatches the named action directly
with both drag and drop flags zero. It exercises the data path independently
of menu presentation.

A carbon-13 labelled fluoroethylammonium cation and chloride require five
atoms, three bonds, net charge zero and one heavy carbon. The expected
identity comes from parsing the disconnected structure separately.
The panel covers both configurations, both component orders and a normal
view or a view disabled before loading. The latter also tests the combined
behavior of the two patches. On the parent Swing has already
set the enabled flag to false when the setup exception is caught.

Each test changes both original molecules after the action, before any
lazy transfer. It then reads the serialized molecule, V3000, V2000,
isomeric SMILES and IDCode locally. Changing each result must leave a
fresh serialized read unchanged. The parent returns only chloride in one
order and only the cation in the other, across all 40 requests.
Both orders preserve the whole labelled salt with the copy fix.
The probe also pastes into initially empty and populated targets.
A read-only request leaves listeners silent. Editable paste sends one
notification and re-copy hands off a detached graph.

A separate repeated-reference case displays the same query graph twice.
Mutation of an atom list, custom label bytes and a coordinate after copy
checks independence from the displayed graph. Mutating the first result
component also checks independence from the second. Both occurrences
survive with the fix.

**Scope limit.** With one displayed molecule the existing action passes
the original reference to the handler. A local serialized read returns a
copy. A subsequent request sees edits made to the source in the meantime.
This was unchanged on every tested build. No conclusion is drawn about
when a platform clipboard might materialize a flavor, and the multiple
component fix does not provide a snapshot guarantee for this case.

## Popup on an unloaded reaction view

[ChemistryPopupTest](../validation/java/src/test/java/ChemistryPopupTest.java)
attaches a read-only view to a JPanel and dispatches a popup-trigger release
on Swing's event thread. Both action masks are zero. A reaction view still
checks whether it can offer **Save Reaction**. Before the first
`setContent`, this dereferences an absent depictor. A non-popup release,
an explicitly loaded empty reaction and the corresponding empty molecule
views provide controls. There are no entries to show in these cases.
The headless checks never request a visible menu.

The proposed extension to chemistryview-002 checks for a depictor before
looking up the molecule count and obtains a nullable reaction once when
building the popup. Copy, fragment templates and save use the available
content. Paste and open retain their independent eligibility rules.
A blanket early return on an absent depictor would suppress useful
commands on an editable empty view. Actual menu rendering, drag gestures
and manually issuing an unavailable copy command remain outside scope.

## Verification and replay

The probe source has a template suffix to keep the test replacement out
of normal builds. Compile it only in a private temporary directory with
the chosen JAR or classpath in `OCL_CP`. The main class is the replacement
itself. Run in a fresh headless JVM and discard the directory after use.

```sh
out=$(mktemp -d)
cp validation/regression/view/ClipboardHandler.java.in "$out/ClipboardHandler.java"
javac -proc:none -cp "$OCL_CP" -d "$out" "$out/ClipboardHandler.java"
java -ea -Djava.awt.headless=true -cp "$out:$OCL_CP" \
    com.actelion.research.gui.clipboard.ClipboardHandler parent
```

Replace `parent` with `copy`, `state` or `both` for the individual or
combined fixes. Each mode requires 26 captures. The popup extension alone
uses parent mode.

* All 26 handoffs per run matched on pin 8b796f0e, release 2026.12.2,
  parent 4a80692d, each individual view fix, both together, combined
  a58766baf, and the popup extension alone or on either combined build.
  Requesting copy-fix expectations from the parent failed on the repeated
  query graph. Applying the two original patches in either order gave
  byte-identical view source matching the combined build.
* Both pinned JUnit popup methods passed twice on the pin and once on
  release, parent and a58766baf. Corrected expectations failed only
  `beforeContent` on pin, parent, each original patch, the pair and
  a58766baf. The standalone Java 8 reproduction also failed on release.
  The extension alone passed both corrected methods. Together with
  ChemistryClipboardTest and ChemistryViewStateTest, the extended pair
  and extended combined build each passed 10/10 using JUnit Console
  with assertions and headless mode enabled.
* The local transfer probe uses the library's actual transferable and
  format parsers, including the combined build's chemistry changes.
  Because the OS handler is replaced, the native clipboard patches are
  checked here only for source separation. Their conversion paths require
  separate tests.
