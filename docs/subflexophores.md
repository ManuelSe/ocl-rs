# Pharmacophore subsets and hit counts

[SubFlexophoreTest](../validation/java/src/test/java/SubFlexophoreTest.java)
checks [SubFlexophoreGenerator](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/flexophore/generator/SubFlexophoreGenerator.java),
its counters, the compact extraction helper, visual fragment provenance
and MDHFeature hit statistics. The synthetic fixtures use independent
point identities, geometry and integer counts.

## Selection and metric controls

Four sites are at the origin and at 3, 4 and 12 Å along the three
orthogonal axes. Their six separations are 3, 4, 12, 5, √153 and √160 Å.
For [half-ångström bins](distance-bins.md), the expected indices are
6, 8, 24, 10, 24 and 25. Each edge has 100 observations at its index.
The sites use distinct soft C, N, O and S interaction types. Checks
recover each original atom, point centre and edge from every subset.
A separate fixture uses two C sites to reduce the number of distinct
types. These are abstract distance graphs, independent of conformer
generation.

- Enumerate all 16 compulsory-site masks. The legal nonempty subsets
  contain every required bit. Compare fixed-size, size-range and repeated
  input list generation without assuming iteration order. The visual API
  requests unique features. The compact API emits all combinations.
  A requested size above the number of sites gives null for a fixed
  size and an empty list for a range entirely beyond the available sites.
- For 120 threshold triples and all 11 subsets of at least two sites,
  the largest populated bin must fall between the inclusive limits.
  After this check the distinct type count must reach the requested
  minimum. The minimum concerns the span of the set. Nearby pairs can
  remain. One observation out of 100 can meet the minimum or exceed
  the maximum. A single site has no qualifying distance. A copied
  generator starts with fresh violation counts.
- Both compact extractors preserve a requested permutation and own the
  chosen histograms. No automatic retention of optional compact atom
  maps is inferred. Weight and mandatory-marker propagation into a new
  query are outside this selection contract.
- PPNodeVizHelper builds points without coordinates from original atom
  memberships. PPNodeVizTriangle holds three live node references and
  initially reports −1. The caller supplies areas of 6 and 18 Å² for
  the right triangles. Ordering, coordinate access, IndexCoordinates
  and sorted point comparisons are tested separately.

## subflex-001 under local review

The fragment generator documents the original indices in the extracted
fragment. [MolDistHistVizFrag](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/flexophore/MolDistHistVizFrag.java)
stores them in `getArrIndexParentNodes()`. This review interprets entry i
as the parent of child i. The underlying node's own index is reassigned
locally in canonical order. There is no other in-tree reader imposing a
different convention.

Selecting points 3, 1, 0 yields sites 0, 1, 3 after canonical ordering.
The stored parent map still reports 3, 1, 0. The first edge then appears
to come from bin 24 instead of bin 6. An already ascending selection
can also change order. Three of four collinear carbon sites are sorted
by their remaining distance profiles. Two parent indices then disagree
with the original atoms and coordinates.

The proposed fragment override moves a point-sized parent map on each
swap. It copies the supplied array on assignment to preserve the caller's
order. The getter remains live. This is separate from
[moldisthist-004](histogram-graphs.md), which deals with mandatory sites
and conformer matrices on the base class.

## subflex-002 under local review

Hard acceptor and donor labels survive a full visual copy. In generated
fragments, the same numeric IDs are interpreted as soft interaction
types. A masked copy can even retain hard mode on its nodes while
using soft mode on the descriptor itself. An acceptor fails the
predicate and a donor lookup without a backing molecule dereferences
null. The acceptor discrepancy also occurs with an explicit formamide
geometry and the original oxygen and nitrogen indices.

The proposed getter on MolDistHistViz exposes the parent mode just as
MolDistHist and PPNode do. The generator sets it on the child before
adding points. Masked copies inherit the parent field directly. Soft
C and O checks are unchanged. Hard aliphatic classification and reused
full-copy destinations are covered separately by moldisthist-003 and
moldisthist-008.

## subflex-003 under local review

[MDHFeature](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/flexophore/MDHFeature.java)
rejects repeated indices within a class. With one active and one inactive
hit the ratio is 1. A rejected second active hit raises it to 2. A
rejected second inactive hit alone lowers it to 0.5. The printed index
lists still contain exactly one entry each. Increasing the counters
after successful insertion preserves both counts on rejection. Duplicate
exceptions, the active-count ordering and positive infinity for an
empty denominator are unchanged.

## Verification

Run offline Maven with `-Dtest=SubFlexophoreTest` and the absolute pin
jar. All 16 methods passed. Direct pin replay, release 2026.12.2, snapshot
4a80692d and the cumulative build with the adjacent histogram proposals
matched the original observations. On each build, the isolated fixes
changed exactly three, two and two tests respectively. All 16 corrected
expectations passed with all three changes. All three Java 8 examples
were run on each unchanged, isolated and combined build. The adjacent
histogram, distance, matching and subset tests passed 73 checks both
on the pin and with the combined correction.

An additional pin sweep applied the fixes independently and together.

| Independent check | Pin discrepancies | With its correction |
| --- | ---: | ---: |
| All ordered nonempty selections of four equally spaced sites, all 16 C/N assignments | 700 of 1,024 parent maps | 0 |
| All 63 nonempty subsets of six hard types by both routes, checking donor, acceptor, both charge signs and aromatic labels | 320 of 320 classifications | 0 |
| All length-four sequences of four possible hits, two per class | 232 of 256 count pairs | 0 |

Each isolated correction left both other counts unchanged. No accepted
observations were edited. Experimental ligand retrieval accuracy
remains untested.
