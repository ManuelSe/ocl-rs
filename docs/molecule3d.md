# Molecule3D graph edits and metadata

The 15 tests in `Molecule3d*Test` exercise the four constructors and 55
declared public source methods of
[Molecule3D](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Molecule3D.java).
The extra `compareTo(Object)` in Java bytecode is a compiler bridge.
Inherited graph operations are sampled at their interaction with 3D state.
Run `python3 scripts/project.py test-java` from a configured checkout.

## Independent checks

- [Properties](../validation/java/src/test/java/Molecule3dPropertiesTest.java)
  compares two ways to obtain the middle three atoms of a five-carbon
  chain. Copying the subset and deleting both ends must preserve the
  original atom map, positions, residue and chain data, interaction types,
  partial charges and remaining bonds. The expected map is
  `[-1, 0, 1, 2, -1]`. Changing the order of a bond in the subset leaves
  the source untouched. Removing the partial charge assignment from the
  table compression step in a scratch build failed only this check among
  the three properties tests.
- [Order](../validation/java/src/test/java/Molecule3dOrderTest.java)
  enumerates all 127 assignments of rigid flags on chains with zero
  through six atoms. The size of the movable prefix must equal the
  number of clear rigid bits. Atom sequence numbers identify the
  original sites across swaps, including both endpoints of each bond.
  The first `isMoleculeInOrder()` can rearrange the graph. The next
  `reorderAtoms()` must do nothing.
- [Hydrogen](../validation/java/src/test/java/Molecule3dHydrogenTest.java)
  exercises all 16 ordered writes of documented values 0–3 under all
  64 combinations of the remaining named flags. A carbon with one
  single bond has occupied valence one plus its attached count. The
  neighboring carbon stays at one.
- [Transfer](../validation/java/src/test/java/Molecule3dTransferTest.java)
  checks an isotope-labeled nitrogen with explicit charge, nonzero
  coordinates and atom map 11. The source is checked again after edits
  to the destination. The test is isolated while an identity-dependent
  diagnostic for an unsupported PPP array is suppressed.
- [Fusion](../validation/java/src/test/java/Molecule3dFusionTest.java)
  uses a literal order of three for C≡N and checks eight stored type
  codes with an existing two-atom graph preceding the appended pair.
  The directional and metal-ligand examples check raw representation.
  No stereochemical assignment or physical coordination model is inferred.
- [Capacity](../validation/java/src/test/java/Molecule3dCapacityTest.java)
  compares shrinking to the exact number of live atoms in `Molecule`,
  `StereoMolecule` and `Molecule3D`, including optional lists and labels,
  and checks growth afterwards. Empty, unbonded, exact-capacity and
  zero-requested-capacity examples cover the 3D wrapper. Shrinking below
  the number of live objects is outside this test.
- [Clear](../validation/java/src/test/java/Molecule3dClearTest.java)
  detects recursive dispatch on the second entry. The guard prevents
  stack exhaustion in the normal suite. A separate time-limited JVM
  with a 512 KiB stack reproduced the unguarded error. The fragment case
  exercises [StructureCalculator.extractFragment](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/flexophore/calculator/StructureCalculator.java)
  with a C–O single bond to isolate destination reuse from transfer and
  bond encoding.

## Java observations and candidate behavior

Each discrepancy has a pinned observation (`PIN = true`) and a separate
candidate expectation in the same test. Ordinary controls are unchanged.

| ID | Pinned observation | Candidate check |
| --- | --- | --- |
| molecule3d-001 | The deprecated parent alias calls the override again until `StackOverflowError`. | Direct parent clear empties the graph. The proposed reset also removes auxiliary metadata and the covalent ligand flag before reuse. |
| molecule3d-002 | The writes 1, 2, 0 give 1, 3, 3. | Replace the count field, yielding 1, 2, 0. |
| molecule3d-003 | Appending nitrogen-15 loses charge, map, coordinates and isotope. A large source index can exceed destination capacity. The standard copy and compression paths drop PPP arrays. | Reuse `copyAtom` with zero ESR offsets and clone integer arrays so PPP survives transfer and deletion. |
| molecule3d-004 | Numeric order 3 is passed as a type and the fused bond has order zero. | Preserve the stored type, including type 4 for the triple bond. |
| molecule3d-005 | With a ligand at index zero the cached movable count can exceed the remaining atom count after deletion. | Invalidate on edits and check the ordered graph size, including copies initiated by the parent class. |
| molecule3d-006 | The old allocation length is used when copying to smaller arrays. Doubling zero bond slots cannot grow storage. | Bound the copies by both sizes and retain at least one slot for compacted storage, consistent with construction. |

`StructureCalculator.extractLigand` uses the movable count and
`insertLigand` uses fusion. The checks above do not cover the full
pipelines. In particular, the fusion check concerns stored bond types.
Translation of ESR groups and fragment query features is outside scope.

## Compatibility details

- The name defaults to `Molecule`. A null name reads back as an empty
  string. Short names take the first token, truncated to 12 characters.
  Equality uses object identity and comparison uses names.
- With neighbor helpers, a normal bonded hydrogen is moved behind
  the heavy atoms. `getCoordinates()` gives a fresh array for the
  `getAtoms()` prefix with live coordinate objects. `setCoordinates`
  copies the components. Position and partial charge checks use exact
  binary fractions.
- The 3D copy constructor has a separate auxiliary map with shared
  values and shares the PPP array. The covalent ligand marker is false
  on the copy. Construction through the `StereoMolecule` overload
  keeps only the parent data. These ownership choices are recorded as
  compatibility observations pending an explicit contract.
- Unset atom and residue sequence numbers are −1. Unset B factors and
  interaction types throw on unboxing. The list deletion overload sorts
  the caller's mutable list and removes entries in descending order.

## Verification

The 15 JUnit tests passed twice on pin `8b796f0e`, on release 2026.12.2
(`fca222ea`) and on `4a80692d`, using `javac -proc:none` and
`java -ea -jar <junit-console> execute` with seven class selectors.
On each build the six candidate tests failed on their respective
unchanged methods. All 15 passed with each isolated candidate and its
matching expectation, then with the six candidates together. The
unchanged Java snippets and the isolated fixes were run in separate
JVMs. Candidate classes and snippets compiled with `javac --release 8`.
The proposed ordered-size cache is transient. `serialver` confirmed
that the default class identifier remained unchanged. Full object
serialization interoperability was not tested.

These are local Java findings and proposed changes pending review.
They do not establish a Rust contract or open the validation gate.

## Fragment graph controls

[FragmentDistanceTest](../validation/java/src/test/java/FragmentDistanceTest.java)
checks StructureCalculator on interleaved components and a terminal plain
hydrogen. The groups omit the plain hydrogen and are numbered from one.
The distance matrix includes it. On chains and cycles of sizes 3 through 12,
compare every ordered pair to index separation or the shorter arc. Reuse
the same matrix for decreasing cutoffs down to zero to detect stale entries.
A disconnected or out-of-range pair has distance −1. These cases also
exercise the calculator independently of the exception in molecule3d-001.
