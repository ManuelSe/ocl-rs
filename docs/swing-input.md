# Headless Swing input and custom atom editing

The tests run on the Swing event dispatch thread with assertions enabled.
Synthetic events are passed to public callbacks. A proxy stands in for the
custom atom window and canvas, holds the close callback and queues deferred
editor notifications. The Swing controls, dialog builder, editor and graph
use library code. No native input or window is required.

## customatom-001

The custom atom tool calls `GenericEditorArea.showCustomAtomDialog`. A
successful edit stores the current settings for the next custom atom and
queues a molecule change event. The test reopens the default form to
inspect those settings. It records message counts, atom identity, map 8,
charge, mass, label, graph size and editor notifications.

- Carbon's rounded mass is 12. The existing window from 12 − 18 to
  12 + 12 admits −6 and −1. Neither can be a mass number. Zero is the
  natural abundance sentinel. The pin stores both negative values and
  copies them into the next settings. IDCode uses eight bits for the mass,
  so they are read back as 250 and 255 respectively. The sorted mass vector
  avoids assuming canonical atom order. The proposed lower guard rejects
  negative input before either state is modified.
- A carbon with two single bonds has occupied valence two.
  `Molecule.changeAtom` rejects conversion to H, D or T there.
  The pin still changes its custom label, stores the attempted settings
  and signals success. The proposed check uses the same occupied valence
  limit before any edit is applied. A blanket check of the return value
  would also discard valid label-only changes because the graph method
  returns false on unchanged atom properties.
- Carbon-13, empty and zero carbon mass resets, a label-only change,
  terminal D and T, four radical states, an abnormal valence, malformed
  input, existing upper limits and cancellation are controls. Graph
  setters, the IDCode format and existing dialog dismissal behavior are
  outside the change. It does not introduce a new isotope table policy.

## pruningbar-001

The displayed axis has two border strips, two thumb diameters and 100
units of usable travel over the default 0–100 interval. Sizes come from
the bar's layout requests. A clipped one-pixel graphics context initializes
the production geometry. No pixels are sampled. A five-pixel motion should
move the grabbed endpoint by five units, reversing sign vertically.

The test presses half a pixel inside the end of either thumb on its center
line. The pin classifies these presses as the entire range or the outside
area because the border is omitted from hit testing. The proposal subtracts
the painted origin during classification while retaining the raw axis
coordinate for drag distances. It also consumes the drag flag at release.
With the pin, a later disabled press and release sent to these callbacks
can repeat the earlier final event. Native delivery to disabled components
is platform-dependent and untested.

Controls include reversed axes, central presses, Ctrl fine adjustment,
saturation preserving interval width, adjusting and final events, IDs,
listener removal, silent updates and repeated resets. The typed event
constructor is checked with the unused endpoint set to NaN. The modal
double-click prompt is excluded. No application-level filter consumer
of this public control was found in the pinned library.

## Verification

`SwingInputTest` checks editable choices, checkbox enablement and event
delivery, text and label state, and editor mouse translation. The native
menu shortcut mask is unavailable in headless mode, so no keyboard
translation or platform-specific shortcut claim is made.

- `Evidence` mapped 115 distinct signatures across 13 parameterless tests,
  including all 33 on JPruningBar, seven on PruningBarEvent and four on
  CustomAtomDialogBuilder. Mapping does not imply full branch coverage.
- `Challenge` passed all 13 on pin 8b796f0e twice, release fca222ea,
  PR parent 4a80692d and union25 on f161e104. The tracked PIN branches
  record observed behavior. Corrected expectations failed on four cases
  on the unchanged parent.
- Each patch applied with zero fuzz, compiled with `javac --release 8`
  and passed its five focused tests on each build. The combination
  passed all 13 on each. Both Java examples ran before, after isolated
  changes and after both changes. The two proposals await review.
- The combined pin passed 102 existing tests selected by
  `(Drawing.*|AbstractDrawing.*|Depict.*|ChemistryView.*|StructureView.*|Editor.*|DrawPanel.*|Coordinate.*)Test`.
  The combined union25 build passed 20 [editor checks](editor-headless.md).
