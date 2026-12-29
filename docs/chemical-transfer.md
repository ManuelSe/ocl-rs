# Chemical data transfer in memory

`ChemicalTransferTest` passes each advertised payload from a Transferable
to the protected conversion method used by the corresponding drop adapter.
A subclass exposes that step without synthesizing desktop events. The
ownership callbacks receive a local Java Clipboard. No operating-system
clipboard, DragSource, DropTarget or JavaFX runtime is used. The thread
context class loader is restored after each test because the serialized
flavor initializer may set it.

## Contracts and controls

- The active flags are independent. Flavor order, advertised types, payload
  classes and rejection of cross-domain requests are checked. The legacy
  direct call for reaction stringFlavor returns a String array even though
  that flavor is absent from the list. Its intent is uncertain and the
  draft leaves it unchanged.
- Mutation after each serialized transfer step must leave the preceding
  molecule or reaction unchanged. Drawing objects are deliberately stripped
  from the reaction copy. The source keeps its annotation.
- Both configurations of a carbon center carry a carbon-13 neighbor, F
  and positively charged N. Four atoms, three bonds, isotope and charge
  are checked independently of canonical identity. The two input IDs must
  differ. Maps 7 and 4 are retained in the molecule object and molfiles.
  The standalone SMILES and IDCode outputs omit these maps. A carbon
  connected by a single bond to an N/O atom list tests query preservation
  across the two molfile writers and [clipboard conversions](clipboard-formats.md).
- The reaction has one reactant, catalyst and product. The carbon-13 and
  oxygen keep maps 1 and 2 while their bond order changes from one to two.
  Both the serialized and reaction SMILES representations are read back.

## Pending dnd-001

1. The adapter prefers V3000 to V2000 when neither a serialized molecule
   nor an IDCode is offered. Its conversion step has no V3000 branch.
   This also rejects the query that the clipboard parser reads correctly.
2. A V2000 methanol record cut after its first atom is explicitly rejected
   by MolfileParser. The adapter returns one carbon and no bonds. The
   drop handler calls onDropMolecule and signals success for non-null
   results. JStructureView, CompoundCollectionPane and SwingEditorArea
   use this adapter. The proposed guard respects parser failures without
   changing the parser's own tolerance of other malformed input.
3. ReactionTransferable lists reaction SMILES and produces the working
   string above, but its support check returns false. JChemistryView
   uses this transferable and the reaction adapter. Removing the special
   exclusion makes the check agree with the listed formats. A consumer
   that checks support may now choose SMILES, with the usual limits of
   this format. Serialized transfers stay first.

These observations do not establish which flavors a given platform
negotiates, whether an external application offers them or how a real
desktop dispatches callbacks. No priority or fallback changes are proposed.

## Checks

`Evidence` resolved 52 distinct signatures across six parameterless tests.
Headless `Challenge` with assertions passed six on pin 8b796f0e twice,
release fca222ea, parent 4a80692d and union30 on b5760015. PIN branches
describe existing behavior. Four of six corrected tests failed on the
unchanged parent. The isolated proposal applied without fuzz, compiled
with `javac --release 8` and passed all six on every build. The standalone
example changed from three false results to three true results on each.

The patched pin also passed 225 existing tests selected by
`(Reaction.*|.*Clipboard.*|Cdx.*|Sketch.*|Molfile.*|.*Transfer.*|.*View.*|WMFExport)Test`.
With clipboard-001 and clipboard-002 applied together with dnd-001, all
13 corrected clipboard checks and six corrected transfer checks passed
on both the pin and union30. Independent review is pending.
