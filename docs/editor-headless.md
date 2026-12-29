# Generic editor chemistry in a headless canvas

The four editor classes exercise the Java model with synthetic molecules,
a 640 × 360 image and `SwingDrawContext`. Menu selections and keys are
delivered through the public event interface. The test adapter supplies
an in-memory clipboard, a temporary RXN file and a queued `runLater`.
The queue is drained after painting so pending notifications can be
distinguished from changes to the graph. No system clipboard, native
dialog, monitor geometry or screenshot matching is required.

## State and presentation

`EditorModelTest` checks molecule identity and rendering options,
coalesced notifications, user versus external changes, unused keys,
initial highlights, atom text, colour controls, drawing objects and the
reaction template table. Its temporary global change is isolated and
restored in a finally block. The paste matrix covers empty and occupied
editors, the fragment-change flag, an incoming wildcard and a labelled
charged nitrogen. It checks selection of the added atom, removal of
incoming colour and the effect of disabling query editing. Reaction
membership is checked against the actual arrow after layout. Markush
coverage checks separation of a core with R1 and a fluorine substituent
with a dummy attachment. No Markush enumeration is inferred.

This slice leaves interactive dialogs, native drag-and-drop, platform
shortcut translation and global replacement of the reaction mapper
outside the scope. No public getter allows the old mapper to be restored.
The policy for existing query features imported after query editing has
been disabled is ambiguous. The keyboard proposal only gates the
documented atom-list edit.

## editorstereo-001

`EditorStereoTest` starts from explicit 2D coordinates of CHBrClF. A C–F
wedge in either direction must specify a different tetrahedral centre.
The unspecified control must differ from both. Identity is measured on
fresh copies to avoid preparing the editor graph during observation.

With assertions off, the pin loses the distinction in the merged graph
after fragment layout for fresh, neighbour-prepared and ring-prepared
inputs. Both wedges give the unspecified identity. The separate fragment
retains its identity. CIP preparation of the input can hide this case.
With assertions on, layout fails at the parity precondition even for
CIP-prepared inputs. Atom coordinate setters invalidate those helpers
on the merged molecule. The proposed change ensures parity after the
last coordinate update and before regenerating stereo bonds. The
reaction and explicit-H carbon-13 cases check the shared path. A single
molecule remains unchanged. Equivalent choices of wedge bond are allowed.

## editorundo-001

The old graph is saved before paste, template use or reaction file
import. The public setter then overwrites the same undo slot with the
replacement before its coordinates have been laid out. The two
overlapping sides of an externally loaded reaction can also be read
back as a single side after Undo. The proposal separates content
replacement from public history initialization and discards a pending
replacement layout on Undo. Programmatic replacement resets history.
An override of the public reaction setter in an external subclass
would no longer intercept the three internal commands.

`EditorUndoTest` requires recovery of a mapped carbon-13 alcohol and
aldehyde pair after a two-carbon alkane/alkene replacement. Paste is
checked before and after repaint. In the assertion-enabled isolated
Undo fixture only, a molecule subclass ensures valid parity immediately
before bond regeneration to isolate the independent layout failure.
With assertions off the original molecule class is used. The stereo
tests always use the original class.

Clear All loses text because the drawing list is cleared before saving.
The bond shortcuts v, 4 through 7, a and b and the fragment shortcuts x
and X have no snapshot. The latter also bypass the query-editing flag.
The proposed snapshots are checked with empty and occupied drawings,
ordinary molecule paste and a rejected ring on a fully substituted
carbon. Rejection must retain an earlier snapshot.

## editorstate-001

`EditorStateTest` needs no paint call. After an earlier fragment list
or reaction, installing a single nitrogen-15 ammonium ion leaves the
old fragments available. Enabling reaction mode then overwrites even
the caller-owned ion with the old graph. Clearing fragment references,
the index map and the side count during replacement makes conversion
agree with a fresh editor. A repeated mode toggle without replacement
retains the current labelled, charged reactant. No in-tree caller of
the public mode switch was identified.

## Checks

The tracked tests retain Java observations. Corrected variants change
the three discrepancy classes' `PIN` constant separately. The model
class reuses the Undo adapter. Java 21 JUnit Console runs used
`-Djava.awt.headless=true` and both `-ea` and `-da`.

- All 20 tests passed under both settings on 8b796f0e, release fca222ea,
  PR parent 4a80692d and the proposal baseline on ec94cac2. The pin was
  repeated with assertions enabled.
- On the unmodified parent, corrected expectations failed in 11 of
  the 15 discrepancy tests with assertions on and 10 with them off.
- All three Java 8 compatible patches compiled separately and jointly
  on each baseline. The isolated corrections passed their respective
  nine, four and two tests. The combined correction passed all 20
  on every baseline under both assertion settings. Patch application
  used zero fuzz, including alongside the earlier drawing deletion fix.
- Each exact PR example was compiled with `javac --release 8` and run
  on all four baselines before, individually after and jointly after.
  The stereo example was repeated with assertions enabled.
- A further 224 existing cases passed with all three corrections on the
  pin. The selection was
  `(Drawing.*|AbstractDrawing.*|Depict.*|Markush.*|Reaction.*|GraphConstruction.*|GraphEdit.*|Stereo.*)Test`.

These are local checks pending independent review. The observations
are limited to model and offscreen behaviour.
