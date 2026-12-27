# Synthon assembly and stereochemical retention

SynthonAssemblyTest exercises all three public static methods of
SynthonReactor. ChemicalSpaceCreator and FragmentPTreeSearch consume
assembled structures. SynthonCreator supplies connector pairs derived
from the same bond. The test uses synthetic building blocks with equal
bond order on both ends and a single pair per matched label.

## Independent expectations

- Equal connector elements starting at 92 mark the ends of a join.
  U, Np, Pu and Am are tested separately. Different labels cannot
  substitute for one another. The empty list and no match return null,
  while an unmatched label on a joined piece survives. Six input orders
  give the same three-piece product. A chain with two terminal markers
  closes to a ring with one bond per remaining atom.
- Single, double and triple bonds are checked directly. The panel covers
  amide formation as a graph operation, carbon-13, nitrogen-15, map labels
  11 and 23 and quaternary ammonium. General charge preservation is not
  assumed because the reaction standardizes the product internally.
  Reusing building blocks after clearing the returned product checks that
  their coordinates and identities survive.
- alignSynthons mutates both coordinate sets. The reference attachment
  becomes the origin and the partner takes the place of its marker.
  Opposite, parallel, perpendicular and nearly opposite planar directions
  check orientation. Unequal marker distances and explicit hydrogens
  check rigid motion. Signed quarter turns, a half turn, zero rotation
  and a 120° turn around the normalized (1,1,1) axis give independent
  Cartesian expectations for eulerRodrigues. The numerical tolerance
  is 1e-11 for these small coordinates.
- Product SMILES are written from local neighbor order. For example,
  replacing the first marker of `[U][C@H](C)O` by the last neighbor in
  `C[C@H](O)[C@H](F)Cl` cycles three neighbors, preserving the tag.
  Closing `[U][C@H](F)CC[C@H](Cl)[U]` gives `F[C@@H]1CC[C@@H]1Cl`
  because the closure digit changes neighbor order once at each end.
  IDCodes compare the independently specified graphs. Stereo-stripped
  graph equality and counts of defined tetrahedral parities distinguish
  connectivity errors from missing or incorrect configurations.

## Observations awaiting review

| ID | Method | Unchanged observation | Proposed correction |
| --- | --- | --- | --- |
| synthon-001 | alignAndJoin | An unnecessary half turn for already aligned vectors changes alkene and tetrahedral configurations with input order. Ordinary hydrogen coordinates also stay behind. | Use the cross and dot products of the two directions, center the partner on its attachment atom and transform every coordinate. |
| synthon-002 | twoWedges | Joining two attachment wedges leaves only one assigned center in all 32 permutations. | Translate the appended atom's parity into the merged order and redraw its stereo bond. |
| synthon-003 | closeStereoRing | Both centers remain assigned but the stereoisomer is wrong in all 64 cases for rings of size 3–10. | Translate both local parities before deletion, then restore defined parities before coordinate invention. |

The pin 8b796f0e, 2026.12.2 and 2026.12.3-SNAPSHOT at 4a80692d
gave the same observations. Each isolated patch corrected its own test
while retaining the other two observations. All 12 tests passed against
the combined corrections with the three scientific expectations enabled.
Three additional fresh JVM runs per build and expectation mode agreed.
The fenced examples were run unchanged before and after each isolated
patch and with all patches together. Focused JaCoCo on the pin covered
134 of 138 lines and 54 of 56 branches in SynthonReactor.

Supplemental local checks per build compared 2,128 ordinary joins with
alkene and tetrahedral variants, 3,264 paired wedges, 64 two-center
closures and 336 mixed closures. These counts include reordered inputs
and atom swaps. Respectively 100, 3,264, 64 and 48 differed before the
changes. The combined patches recovered all 3,476 mismatches without
losing any prior matches. Separate absolute, AND and OR group checks
covered same and distinct group numbers on both joins and closures.
These are graph tests, with no assertion of synthetic feasibility.

The candidate changes can change canonical product identities. Cached
products and downstream descriptors for affected joins should be rebuilt
from their original synthons. Conflicting bond orders, repeated use of
one marker on more than two ends, zero-length marker bonds and 3D
alignment are outside this panel.
