# Compound collections

`CompoundBatchTest` and `CompoundExportTest` exercise the four standard
models and the actual compound pane commands. Swing operations run on the
event dispatch thread. Both drag and drop are disabled in the constructor.
Paste receives an ordered list from an in-memory ClipboardHandler subclass.
The pane constructs its own FileHelper, so the file test loads the original
pane bytecode in a private class loader with a selector returning a temporary
path. The writer and file parsers are the library implementations. These
tests open no desktop, system clipboard, native drop target or chooser.

## Models and edits

- Molecule storage retains the original object. Indexed insertion, replacement,
  deletion, bulk replacement and clear are checked with inclusive event ranges.
  An unsubscribed listener gets no further calls. The molecule example
  retains its map, isotope, atom selection and color.
- The native model keeps both object and encoded entries. An unsupported
  object reads back as null. IDCode and IDCodeWithName yield fresh copies.
  The latter keeps the name separately. Carbon-13, positive charge and the
  distinct identities of opposite configurations survive compact storage.
  Maps, selection and color are absent from these decoded examples. The
  IDCode class comment mentions selection and color retention, but the
  writer uses default Canonizer options. No encoding change is proposed.
- Filtering a preloaded model with a single C–O fragment keeps ethanol and
  dimethyl ether in order. Water, ethane, methylamine and a separate carbonyl
  control do not match. A pasted N/O atom list survives in fragment mode.

## Pending compoundcollection-001

1. Appending two rows to two existing rows reports `2..1` rather than the
   new positions `2..3`. An observer iterating that inclusive range would
   process nothing. The underlying four records are present. The pane
   repaints even for a reversed range.
2. Paste repeatedly inserts at one index. Methanol followed by ethanol is
   stored with ethanol first. This differs from the order-preserving model
   append used by file import. The proposed correction advances the index
   after each accepted molecule. Empty and single pastes are controls.
3. Compact records contain the IDCode, a space and the encoded coordinates.
   The DataWarrior writer splits only when the space is absent. Ordinary
   compact output has a joined structure field and an empty coordinate
   column. The reader returns null from getCoordinates2D(). For a bare
   IDCode the attempt to take a substring ending at -1 throws. The latter
   case was run separately in short-lived processes because the exception
   bypasses writer.close().

The tests check the header row count, structure type, 2D coordinate type,
parent column, tab-separated fields and reimport in the same order. The
first ethanol drawing has two equal perpendicular unit bonds. Normalizing
the three pair distances by mean bond length gives 1, 1 and √2. These
axis-aligned displacements are at zero or the maximum coordinate delta,
so a tolerance of 1e-6 covers floating-point rounding without admitting
an ordinary 120-degree redraw. Absolute placement and scale are outside
the relative 2D format. Both the corrected compact export and unchanged
molecule-backed control recover that triangle and the second stereochemical
record. V2000 and V3000 SD exports retain the labeled stereoisomer.

No claim is made about native clipboard order, highlighted insertions,
modal rejection dialogs, file chooser behavior or 3D export. Prior
[clipboard](clipboard-formats.md) and [transfer](chemical-transfer.md)
checks cover separate conversion layers.

## Verification

`Evidence` resolved 86 distinct signatures including 46 collection signatures
in eight parameterless cases. Headless `Challenge` with assertions passed
all eight observations twice on 8b796f0e and once each on release fca222ea,
parent 4a80692d and union31 on 7621a47a1. Three corrected expectations
failed on the unchanged parent. The isolated proposal applied without fuzz,
compiled with `javac --release 8` and passed all eight on each build. The
batch example and independent export probes with and without coordinates
were run before and after the change on all four builds.

The corrected pin passed 304 previous tests selected by
`(Reaction.*|.*Clipboard.*|Cdx.*|Sketch.*|Molfile.*|.*Transfer.*|.*View.*|WMFExport|Editor.*|Dwar.*|Compound.*)Test`.
The proposal and dnd-001 together passed the eight collection checks and
six transfer checks on the pin and union31. Independent review is pending.
