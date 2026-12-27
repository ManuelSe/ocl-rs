# Products from generic reaction templates

[ReactorTest](../validation/java/src/test/java/ReactorTest.java) exercises
[Reactor](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/reaction/Reactor.java)
with hand-written generic edits and independent product structures.
Run `python3 scripts/project.py test-java` after central registration.

## Expected outcomes and state

* Increase the C–O order in an alcohol to form a carbonyl. Reject
  tertiary alcohol sites at the free valence check. On the pin
  `setReactant` can still return true because the generic fragment was
  present. Replacing a reactant invalidates the product cache. Earlier
  returned products remain usable.
* Ethylene glycol has two equivalent matches. Glycerol has two equivalent
  terminal sites and one distinct central site. Check raw and unique
  results, including all positive caps through five. Compare sorted
  multisets of ID codes derived from separately drawn expected graphs.
  Verify each generated molecule against the corresponding ID code and
  mapped reaction at the same result index.
* Two unequal bromide sites and two unequal alcohol sites give four
  distinct combinations. With charge correction enabled, acetate can
  supply the ester oxygen. Its input charge remains unchanged. Test
  cleavage to two products, sparse generic labels, map uniqueness,
  element balance across paired labels and atom order permutations.
* The single/double and double/triple query sets test increases,
  decreases, unchanged orders and forbidden inputs. For substitution
  with one entering and one leaving atom at the same ligand position,
  retention preserves the SMILES tetrahedral sign and inversion swaps
  it. Exercise both enantiomers and several ligand orders. Verify remote
  stereo and an isotope separately. The examples check graph operations
  without asserting experimental reaction feasibility.

## Pending findings

The pin 8b796f0e, release 2026.12.2 (fca222ea) and snapshot 4a80692d
show the same results. The PIN assertions retain observations. A separate
copy checks the proposed changes.

* **reactor-001** (`emptyMapping`). With no usable matches, the mapped
  getter still reads combination zero. With incomplete input, full mapping
  dereferences a missing match list. Skip map preparation and return
  empty arrays until a combination exists. Replacement must recover.
* **reactor-002** (`incomingMap`). A prior label on the terminal methyl
  of butan-2-ol can redirect the product bond to that carbon. Label 1
  yields butanal. Label 2 can even remove the oxygen and close a ring.
  Use only current transformation labels for lookup. Keep the original
  molecule's map numbers and automatic/manual distinction.
* **reactor-003** (`shiftedRacemate`). A disconnected chloride before
  the reacting molecule changes atom numbering during cleanup. An
  adjacent untouched stereocenter is put in an AND group instead of the
  carbon where bromine was replaced. Translate the saved indices through
  the deletion map. A trailing spectator must make no difference.
* **reactor-004** (`emptyLimit`). At a zero maximum, the pin returns
  arrays with null entries and may construct one mapped reaction. The
  documented parameter is a maximum, but zero has no stated special
  meaning. The proposed interpretation is an empty result for zero
  and IllegalArgumentException for a negative maximum. This changes
  earlier behavior. In-tree ChemicalSpaceCreator callers use
  Integer.MAX_VALUE, also used by the convenience constructors.
* **reactor-005** (`booleanConstructor`, documentation only). The
  two-argument overload promises mapped output but enables only uniqueness
  and optionally coordinate retention. The constructor also passed false
  for mapping before the mode flags were introduced in commit 4598aeeb.
  Document the flags needed for mapping. The runtime expectation stays
  the same.
* **reactor-006** (`detachedMaps`). Cleaving methoxyethane can leave
  positive labels on the reactant that have no counterpart in the
  retained products. Check both orientations, a disconnected ion and
  both sides after explicitly preparing neighbor helpers. Collect the
  surviving labels across every product in the combination and remove
  orphan labels from the copied reactants. The standard Java BitSet
  used for membership is also used in SmilesParser.

## Verification

* Local `python3 scripts/project.py verify` passed with temporary
  registration and refreshed inventory and review inputs. Rust stays closed.
* Each build ran 17 tests under both expectation sets before patching,
  with each of six isolated patches and with all applied. All 48 runs
  matched the expected named differences. The proposed outcomes failed
  five tests before patching, four with any one behavioral fix, five
  with the documentation edit and none with all changes. Reverse
  application produced identical sources. All 54 draft example runs
  matched after compilation with `javac --release 8`. Seventy adjacent
  reaction and search tests passed on the combined pin.
* Separate trials varied real atom order, mode, label position, label
  value and assignment type. On each build 40/540 products were wrong
  before reactor-002 and zero afterward. Across all ligand permutations,
  both signs and three spectator arrangements 96/144 racemizations were
  misplaced before reactor-003 and zero afterward. Each isolated patch
  left the other trial's results unchanged.
* For reactor-005, generated Javadoc reflected the revised constructor
  description on each build and recompilation produced byte-identical
  class files. The pre-existing Javadoc warning about an ampersand in
  the mode constructor remained. Reactor also reports unchecked operations.
* Focused JaCoCo 0.8.13 on the pin reached 390/466 lines and 330/438
  branches. Pseudoasymmetry, exceptional bond types, exact coordinate
  layouts and very large Cartesian products remain outside this panel.
