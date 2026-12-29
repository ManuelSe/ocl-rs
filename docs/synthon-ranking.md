# Synthon ranking and fragment selection

[SynthonRankingTest](../validation/java/src/test/java/SynthonRankingTest.java)
and [FragmentPipelineTest](../validation/java/src/test/java/FragmentPipelineTest.java)
add eight checks to the [fragment search cases](fragment-tree-search.md).
The [pinned chemistry sources](https://github.com/Actelion/openchemlib/tree/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem)
supply the library and search implementations. All inputs are synthetic.

## Independent expectations

- Each side of a methyl and hydroxyl join has one U connector and
  one real atom. The two nodes share one edge. The real oxygen supplies
  one donor and one acceptor. Two chemically identical methyl blocks
  with distinct IDs must each produce a methanol hit. The synthon rows
  in a simple combinatorial hit preserve both IDs and the reaction.
- Unit sizes contribute 0.3 to the score. Feature overlap contributes
  0.7 times the Dice ratio. Identical, disjoint and partly overlapping
  features therefore score 1, 0.3 and 0.3 + 0.7 × 2/3. Joining equal
  weights at 1 and 0.3 gives 0.65. Choosing the best of the ordered
  alternatives produces the same rank. Single and bulk insertions must
  maintain descending order and preserve insertion order on that tie.
  This is a controlled feature experiment. Actual product identifiers
  are checked separately.
- A three-role chain uses U and Np. Merging oxygen and nitrogen choices
  on an existing Np key appends the second choice and leaves its source
  intact. A C–O substructure filter accepts labelled ethanol by default.
  Including atom mass excludes the carbon-13 site. Both filters exclude
  ethylamine and accept unlabelled ethanol after the negative examples.
- Single-bond selections of ethanol give C–O and C–C. Selecting both
  gives ethanol. Changing the original oxygen to nitrogen after worker
  construction must leave these selections unchanged. One synchronous
  worker preserves input order, duplicate selections and masks through
  the output pipeline. The caller closes the output. An empty input and
  a new selection check completion state on reuse.
- The two single bonds of propane give one unique fragment. The two-bond
  graph differs. Coordinate strings do not determine fragment equality.
  Sample summaries sort on bond count and distinguish the exact count
  from a supplied upper estimate. The estimate is a test input.
- A fingerprint leaf with bits 0 and 64 contains an across-word query.
  Bit 65 misses and must clear the previous result. Neither case may
  change the query.

## Scope and evidence

Only `rankingAfterSearch` reads the private `edgeLinkTable` field.
`SearchResult` has a private constructor and no public factory or accessor
on the search object. The test first performs an ethanol search and uses
a populated cell, restores its original list in a finally block and checks
the public hits again. A change to table storage could require revising
this probe independently of the chemistry.

JUnit Console with assertions enabled and four active processors ran the
two new classes alongside `FragmentTreeSearchTest`, `FingerprintTreeTest`
and `BondSelectionTest`. All 41 tests passed twice on 8b796f0e and once
on 4a80692d. All 41 passed on combined build 96c88f91 with the three
older suites' correction expectations enabled in disposable copies.
The eight new cases use identical expectations across all runs.

A separate probe merged a source into an empty destination with
`addFragmentMatch` and then appended a second choice on that key.
Both lists grew on all three builds. No independent ownership guarantee
or production call adding a second choice on the same key after this
merge was identified. No product discrepancy was established.

Parallel exhaustive generation remains outside this evidence. In
`ExhaustiveFragmentGeneratorParallizer` each worker is configured for
ten million entries. The map insertion and increment steps warrant
a separate concurrent count check. No lost count was demonstrated here.
