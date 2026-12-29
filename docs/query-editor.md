# Query editor and bond ring ranges

`QueryEditorTest` uses the same atom and bond query builders invoked by
GenericEditorArea. A private proxy replaces the modal host. Real Swing
controls, their change listeners and the OK and Cancel callbacks run on
the event dispatch thread. No desktop, operating-system clipboard or
JavaFX toolkit is involved. The tests drive public builder methods
directly. They do not test platform-specific window management.

## Editing query features

Four changes are pooled in pending queryeditor-001.

- **Atom lists.** The shortcut X in the atom list parser expands to fluorine,
  chlorine, bromine and iodine. It should commute with nitrogen in a list.
  The pin loses subsequent entries when X is encountered. N,X and the
  explicit expansion serve as controls. Allowed and excluded lists are
  tested against individual elements, including oxygen as a nonmember.
- **Electronegative neighbours.** A carbon with two drawn fluorines already
  requires at least two in these targets. The choice “1 or 2” should still
  exclude a third. The same boundary is tested for “1,2, or 3” and “2 or 3”
  when three are drawn. The 55 comparisons vary the drawn count from zero
  to each upper bound and the target count from zero to four. The pin
  admits excess neighbours if the drawn count equals the upper bound.
- **Oxidation.** Molecule defines a four-bit field with zero reserved and
  offset seven. Code 15 represents +8. The pin provides only indices 0–14
  and throws on opening a valid saved query. An IDCode round trip retains
  the field. For the graph controls, each formal double bond from osmium
  to oxygen contributes +2, so four match and three do not. Full ring
  helpers are explicitly prepared to avoid the separate
  [oxidation-001 issue](oxidation-states.md).
- **Bond ring state.** Selecting a six-membered ring and then choosing a
  non-ring bond disables the size selector. The pin applies the old size
  anyway. Neither ethane nor cyclohexane matches. The correction accepts
  ethane and rejects cyclohexane. A separate active six-membered query
  accepts cyclohexane, rejects cyclopentane and survives a cancelled edit.
  Cancelling an atom edit and reopening a one-to-four-atom bridge are
  independent controls.

The proposal changes builder input handling. Queries already saved with
missing constraints cannot be repaired automatically.

## Bond ring search

`BondRingRangeTest` isolates pending substructure-004 from the editor.
BondQueryFeatureDialogBuilder labels its two large-ring choices 8 through
11 and at least 12. AbstractDepictor prints 8–11 and >11, respectively.
SSSearcher documents the same distinction but tests the first interval
with an inclusive upper bound of 12.

The query is a single C–C bond. Targets are synthetic cycles of 3 through
16 vertices with one single bond between each consecutive pair and a
closing edge. Every bond belongs to exactly one cycle, so the smallest
ring size must equal the vertex count. The test checks every perceived
bond size before searching. For a matching n-cycle the expected number
of distinct atom pairs is n and the number of directed embeddings is 2n.
An acyclic four-carbon chain is a negative control. Tests cover all seven
nonzero codes. On the pin, code 1 also accepts every bond in the 12-cycle.
The correction removes that one size and retains the code 2 matches.
The indexed path with an IDCode query and the bypass of the index agree
at 11, 12 and 13. Fused ring perception is outside this panel.

## Verification

Headless `Evidence` resolved 41 distinct signatures across nine parameterless
tests. `Challenge` with assertions passed the pinned observations twice on
8b796f0e and once each on release fca222ea, parent 4a80692d and union35
on d179ee18c. Six corrected expectations failed on the unchanged parent.
Both isolated patches applied without fuzz and compiled with
`javac --release 8`. Six editor and three ring tests passed separately and
all nine passed jointly on each build. The two Java examples were run on
every baseline and its respective isolated fix. Reverse patch checks
confirmed substructure-001 through -003 are already present on the parent.

The jointly corrected pin passed 413 prior tests matching
`.*(Search|Editor|Substructure|Reaction|Query|Atom|Ring|Match|Subgraph|Oxidation|Smarts).*Test`.
Both proposals await independent review.
