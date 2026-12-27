# Fragment selection, measurements and reports

`ExtendedSelectionTest` and `ExtendedMeasurementTest` supplement the
[graph helpers](extended-graph-functions.md) and
[structural counts](extended-group-functions.md). The two compiled classes
reference the 45 previously unentered public signatures of
`ExtendedMoleculeFunctions`, including its constructor. The 23 new tests
cover representative behavior. This does not establish full branch or
chemical-domain coverage.

## extfunc-010 · Selecting a disconnected component by IDCode

`getBiggestFragmentIDCode` parses with `IDCodeParser(false)`, splits
components and encodes the selected component again. The parser Javadoc
explicitly warns that the stereo bonds needed for re-encoding cannot be
assigned when coordinates are missing. A disconnected bare IDCode for
sodium lactate loses the assigned carbon configuration. Both Z-but-2-ene
and unspecified but-2-ene can become E after a separate water molecule
is removed.

`tetrahedralSalts` and `alkeneSalts` compare against separately constructed
components and verify distinctions between the specified and unspecified
forms. The proposal reparses a disconnected bare record with coordinate
invention. This incurs an extra parse and a layout step. The original
return for a connected input and the use of supplied 2D or 3D coordinates
are preserved. The first component with the largest explicit atom count
wins ties. The direct molecule helper returns its original argument when
already connected.

A separate comparison used 2,470 records including absolute, AND and OR
configurations, alkene and imine geometry, isotopes, achiral controls and
five small-component choices. Half included 2D coordinates. On the pin
and snapshot the change repaired 1,140 bare inputs with no newly failing
comparisons. The remaining 40 differences also occur with the old path.
They involve all-relative groups in `Cl[C@@H](F)[C@H](F)[C@H](F)[C@H](F)Cl`
and `Cl[C@@H](F)[C@@H](F)[C@@H](F)[C@H](F)Cl`. See
[canonical-006](canonizer-api.md). All 2,470 matched the independent
component construction with the combined corrections. Coordinate
invention is not guaranteed to reconstruct every complex projection.

## extfunc-011 · Excluded atoms in substructure matches

`SSSearcher.getMatchList()` documents an index of −1 for an excluded
query atom. The query CO with O excluded selects the carbon of CN and
rejects the carbon of CO. Its match in CN contains one real atom. The
current deletion and coloring methods can use the missing index as
an array subscript or include it in a color record. The proposal skips
exactly −1. A successful all-excluded match therefore selects no atoms.

`excludedSites`, `multipleExcludedMatches` and `excludedColors` cover both
query orders, first-match coloring, single-match deletion and removal
of the union of overlapping matches. A second match still causes the
single-match method to throw. Multiple queries are applied sequentially
to a copy. The wildcard removal helper deletes atomic number zero.
A SMARTS any-atom query on carbon is a separate case.

A local sweep labeled each vertex of chains of length one through five
with C, N or O. For every required and forbidden element pair and both
query orders, a vertex was selected when it had the required element and
no neighbor of the forbidden element. Of 6,534 cases, 3,582 had matches,
including 2,250 with one match. The matcher agreed throughout. Every
positive case failed the original color-record, MCS coloring and batch
removal checks. All unique hits also failed single removal. The corrected
cases passed on the pin, snapshot and combined build, including the
no-match controls.

## extfunc-012 · Diagnostic type names

`analyzeMolecule` creates atom types in the charge-aware cLogP mode but
prints them with the full neighbor table. Methanol's carbon code is
2 + (16 + 5) × 2¹⁵ = 688130. Neighbor code 5 means a small heteroatom in
the encoding used here. The full table calls it fluorine. Code 9 similarly
becomes chlorine. The proposal uses the matching formatter overload.
`simpleNeighborLabels` checks the numeric bits and printed classes for
eight neighbors. Additional controls check carbon, acid and base output.
No prediction parameters or calculated atom types change.

## Other conventions

- `setAtomBridge` describes its minimum in bonds. The bond query editor
  and `SSSearcher` actually count **intervening atoms**. A path with k
  intervening atoms contains k + 1 bonds. The tests combine all 256
  representable minimum and span pairs with 32 chain lengths, checking
  both endpoints and the cleared prior ring feature. Zero minimum and
  zero span leave an ordinary single bond. This records existing query
  semantics without changing the encoding.
- All 772 connected labeled simple graphs on one through five vertices
  supply independent shortest-path matrices. Centers minimize the sum
  of squared distances. Peripheral points maximize it. The restricted
  overload is checked for all 23,170 nonempty subsets. Cross-products
  preserve supplied order and repetitions. The median rounds a
  nonnegative half-integer upward.
- The Cartesian fixture uses distances 5, 12 and 13 and a rigid translation.
  The centroid is unweighted. The full matrix includes explicit hydrogen.
  The reduced matrix and coordinate reset use the ordinary atom range,
  which includes D and T but leaves plain explicit hydrogen in the tail.
- Neutral formulas for 20 amino acids are specified independently.
  A residue and a terminal OH represent one free amino acid. Each of
  the 400 ordered dipeptides subtracts one water from the two free
  formulas. Hydrogen isotope bins are checked separately.
- The broad donor and acceptor predicates are structural flags. The
  acceptor check includes all N and O, including ammonium. The donor
  additionally requires a hydrogen. These rules do not establish
  physical hydrogen-bond acceptance. Other controls distinguish replacing
  elements, replacing bond orders and creating a separate carbon copy.

## Verification

Offline Maven ran the two new tests and the two preceding extended-function
classes, passing 43 tests. Direct JUnit runs passed on the pin twice,
2026.12.2, 2026.12.3-SNAPSHOT and the local combined parent `5569b248`.
Exactly the six linked tests failed their corrected expectations on each
unchanged parent. Each isolated pin and snapshot correction changed only
its linked tests. All 23 new tests passed with all three changes, and
all 43 passed with the earlier extended-function corrections. An adjacent
15-class panel passed 152 tests on the pin, patched pin and patched
combined build, with no skips. All three Java 8 examples were run on
the three unchanged versions, isolated pin and snapshot overlays and
the two combined snapshot builds. Accepted outputs are unchanged.
