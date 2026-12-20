# Substructure matching audit

`SubstructureAuditTest` exercises `SSSearcher` and the exclusion path through
`SSSearcherWithIndex`. Every test constructs its own fragments and targets.
The Java observations below agree on the project pin
`8b796f0e9e24d0e216baf42419806ed62f863ccf` and the comparison build
`2d39ecf3a22dc46549cd3f963e3bfa919c16ac6c`. The comparison build does
not replace the project pin.

## Independent checks

- `pathEmbeddings` uses two cyclopropane rings joined by a single bond.
  From the input edges alone, an ordered three-carbon path is a triple
  of distinct vertices whose first and last are adjacent to the middle.
  Each degree-two vertex gives two ordered paths and each degree-three
  vertex gives six. The 20 paths reduce to six atom sets, one per ring
  and four spanning the central bond. Masking one end of that bond
  leaves six paths on one ring. Masking both leaves none.
  All 720 vertex labellings are checked with all three masks in five
  modes (10,800 searches). The tests check exact ordered embeddings,
  unique atom sets, maximal disjoint selections, first match membership
  and existence without a mapping. Separated matches need not maximize
  the number selected. No particular traversal order is required.
- `tetrahedralOrbits` permutes F, Cl, Br and I around one carbon.
  A permutation with odd inversion count must reverse the SMILES winding
  to preserve configuration. Both windings for all 24 orders and the
  unspecified centre are checked with and without the stereo flag.
  `alkeneDirection` uses reversal of the path, reversal of both slash
  directions and inversion of just one slash as E/Z controls.
- `neighborAndChargeFlags` counts directed edges from terminal and
  internal carbons and distinguishes neutral from protonated nitrogen
  under explicit charge matching. Each set of match flags uses a fresh
  searcher. `atomAndBridgeConstraints` checks ring, aromatic and negated
  element selections, then verifies N–O bridge endpoints and every
  internal atom for lengths one and two with zero and three as controls.
- `anchoredExclusions` checks two independent exclusions on carbon,
  a free amine alongside an amide in both atom orders, and an amide
  alone. Excluded atoms must have mapping entries of -1. All SMARTS
  patterns are parsed in SMARTS mode with warnings enabled and checked.
  These cases do not imply full SMARTS support.

## substructure-001 · Switching to unique counts

`uniqueAfterOverlap` counts C–C in butane twice on one searcher with
unchanged default match flags. There are three bonds and two symmetry
classes (terminal and central). The second search returns one class
after ring, parity or CIP preparation. A graph built directly with
`addAtom` and `addBond` throws `NullPointerException` in
`StereoMolecule.getSymmetryRank`. In `symmetryControls` a fresh unique
search and a search with simple symmetry helpers prepared both return
two. The controls also distinguish orientations with fragment context
ranks and verify cyclohexane path counts of 12 rigorous, six overlapping
and one unique.

In `findFragmentInMolecule`, changing the count mode raises the required
helper level. Cached features allow `setupAtomAndBondFeatures` to skip
both helper requests. This is separate from changing match flags.
Requesting symmetry helpers on the query and target in unique mode
restored two matches for both input routes.

## substructure-002 · Exclusion-only semantics

`exclusionsOnly` checks all six count modes for single, connected and
disconnected exclude groups. When all groups are absent there is one
match with no mapped atoms. Existence mode stores no mapping. Presence
of even one forbidden group defeats the search. The indexed wrapper
removes exclude groups when preparing its index and delegates the final
check to the same matcher. Both routes agree on presence and absence.

The [method comment](https://github.com/Actelion/openchemlib/blob/2d39ecf3a22dc46549cd3f963e3bfa919c16ac6c/src/main/java/com/actelion/research/chem/SSSearcher.java#L492)
still promises zero for every exclusion-only query. In
[59c819911](https://github.com/Actelion/openchemlib/commit/59c8199112791e7ebf07b70246a48397acf3e603)
the zero-result guard was removed and explicit handling was added for
an empty required graph and for termination after the absence check.
The proposed correction is Javadoc only. The tests preserve this
deliberate absence test.

## substructure-003 · Mixed absolute and relative stereochemistry

`mixedStereo` requires a match at one absolute centre and two members
of one AND or OR group on a chain with distinct halogens. An identical
target or inversion of both group members preserves the required
configurations. Inverting one member breaks the relative configuration.
All four searches throw `ArrayIndexOutOfBoundsException` with either
group type, even after preparing parities, CIP or all helpers.
`relativeOnly` checks all eight inversion combinations without the
absolute constraint and confirms that adding the constraint rejects an
inverted absolute centre.

`doTHParitiesMatch` checks the absolute centre and counts two relative
centres, then tries to put all three in a two-entry array. Skipping
absolute centres when populating that array restored the expected counts
of 1, 0, 0 and 1 for each helper level and group type.

## Verification

Run the validation Maven project with `-Dtest=SubstructureAuditTest test`
and the selected local jar supplied through `-Docl.jar`. All 11 tests
passed twice against each unmodified build, with zero skips. Two tests
characterize observed failures pending review. Separate local checks
compiled each proposed change against the comparison jar and ran its
corrected case and controls. All 11 methods also passed with the changes
combined and only the two failure expectations corrected. These checks
cover the named cases and do not constitute independent issue approval.
