# Substructure search and mapped reactions

[search-v1 cases](../validation/search/cases.json) are original synthetic graphs for
the pinned 2026.12.1 build. Run [SearchReactionTest](../validation/java/src/test/java/SearchReactionTest.java)
via `python3 scripts/project.py test-java`. All comparisons are exact. The
shared data describe the count matrix and oxidation. Other tests construct
API-specific feature flags, atom masks and invalid mappings in Java.

## Independent expectations

Parse SMILES with MODE_NO_STACKTRACES and set the query fragment flag.
Use default match flags. Each string pair gives two zero-based target atom
indices in query atom order, in input order with no explicit hydrogen.
Indices are single digits in this corpus. Count vectors are existence, first,
separated, overlapping, rigorous and unique, in that order. The rigorous
oracle is the full list of ordered, element-compatible edges of the required
bond order. A symmetric CC edge contributes two orientations, CO one, and
a carbonyl zero for a single CO query. Each undirected edge contributes one
overlapping match. In the path, star and triangle every pair of edges intersects.
In the split graph the two edges are disjoint. These examples avoid any
assumption that greedy separation finds a maximum matching. Each positive
case has one orbit of matching edges. Reversing both directed inputs
preserves all six counts and changes the returned indices.

NCCO has two terminal heteroatoms. An N/O list and its complement partition
the four wildcard hits. Excluding attached oxygen keeps only carbon 1 or,
after reversing the input, carbon 2. Masking propane's central carbon
eliminates every edge. A default carbon query ignores target isotope mass,
while explicit mass comparison distinguishes unspecified mass from carbon-13.

The model edit CCO to CC=O assigns maps 1 to 3 by SMILES atom order on
both sides. Only maps 2 and 3 change bond order. Neutral carbon valence
four and oxygen valence two imply six then four implicit H. This tests
heavy-atom and charge conservation for an oxidation half-reaction, with
hydrogen loss and no claim of balancing reagents. Round-trip the mapped
ReactionEncoder text without coordinates, check by map number and compare
to omitting mapping. Duplicate maps on either side must be rejected and
sparse pairs compacted. The CO to C=O Transformer must reject a saturated
tertiary carbon with no free valence for the extra bond order.

## Pinned discrepancies after upstream merges

[PRs 190 and 191](upstream-review.md) merged upstream. The tests retain the pinned behavior.

- **search-001**. Switching cMatchAtomMass on or off between calls on one
  SSSearcher preserves the previous result in both directions. Calling
  setMol again with the same objects restores the correct result.
  [setupAtomAndBondFeatures](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/SSSearcher.java#L1437-L1451)
  reuses validity flags without checking the mode used to compute them.
- **reaction-001**. After validateMapping, each positive map occurs once
  per side with matching element. isPerfectlyMapped nevertheless returns
  false. The [product guard](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/reaction/Reaction.java#L410-L420)
  rejects equality to the highest assigned map number.

These pinned characterizations must fail on a changed result until reviewed.
The suite does not cover exhaustive SMARTS, reaction stereochemistry,
multi-reactant mapping, or the full reaction file format matrix.
