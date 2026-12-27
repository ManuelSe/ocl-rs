# Canonical traversal of aromatic rings

[AromaticSmilesTest](../validation/java/src/test/java/AromaticSmilesTest.java)
covers **smiles-004**, a proposed correction under local review. The public
[IsomericSmilesCreator.createSmiles](../upstream/openchemlib/src/main/java/com/actelion/research/chem/IsomericSmilesCreator.java#L63)
promises canonical output. This was a design goal in
[upstream issue 20](https://github.com/Actelion/openchemlib/issues/20).
[Issue 180](https://github.com/Actelion/openchemlib/issues/180) reports the
three-string cycle for `Cc(cc1)cc2c1nccc2`. The test replays that input
over six passes. Every IDCode stays the same. The separate
[SMILES audit](smiles-audit.md) also records the different naphthalene
spellings on reading direct aromatic and explicit Kekulé output.

## Cause and scope

The pin alternates between two strings for pyrazine, `n1ccncc1`.
Swapping atom indices 0 and 4 can be sufficient. Reordering any one pair
changes the string in four of the 15 possible swaps. For 2,2′-bipyridine
the count is five of 66 swaps. The free ligand reproduces the variation
seen in [coordinated bipyridine](dative-stereo.md).

The two inputs `N1=CC=NC=C1` and `N1C=CN=CC=1` have opposite placements of
all three double bonds. The central rank refinement in
[Canonizer](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Canonizer.java#L3377)
ignores aromatic bond-order differences. In contrast, the
[writer's next-atom choice](../upstream/openchemlib/src/main/java/com/actelion/research/chem/IsomericSmilesCreator.java#L505)
prefers double bonds over single bonds. Reassigning the alternating
bonds can therefore change traversal even though explicit double bonds
are suppressed during aromatic output.

The proposal gives a double bond the same traversal weight as a single
bond only when both aromatic and
[delocalized](../upstream/openchemlib/src/main/java/com/actelion/research/chem/ExtendedMolecule.java#L1835).
It leaves stored bond orders untouched. SMARTS and explicit Kekulé output
retain the existing traversal. The stronger test for the local candidate
requires the aromatic spelling to survive a Kekulé round trip in the
older naphthalene control. Its original pinned assertions remain intact.

## Independent expectations

The two exhaustive families are graph tests. No assumption of chemical
stability is made for nitrogen-rich rings. Each non-junction C carries
one H. Pyridine-like N and both fused carbon junctions carry none.
The graph partition is computed from element sequences before reading
any Java identity. Each input is checked for composition and valence
consequences, and the encoded SMILES must give back the source IDCode.

| Graph family | Inputs | Expected classes | Pin IDCodes | Pin strings | Corrected strings |
| --- | ---: | ---: | ---: | ---: | ---: |
| C/N six-cycle | 64 | 13 | 13 | 18 | 13 |
| Two fused rings with two fixed C junctions | 256 | 76 | 76 | 144 | 76 |

Rotation and reflection of the six-cycle generate every equivalent
sequence. In the fused graph the degree-three junctions are uniquely
identified as a set. The two four-atom paths between them can be
exchanged or reversed together. The four symmetries fix respectively
256, 16, 16 and 16 words, giving 76 orbits. The tests require one
identity per orbit and forbid sharing an output across distinct orbits.
Additional controls cover all three diazine isomers, tetrahedral and
alkene configurations, an isotope-labelled mapped ring, heteroaromatics,
a non-aromatic diene and the two unaffected output modes.

## Output compatibility

The [local NCI development panel](chains.md) was read once per build with
seed 42, followed by a second write after parsing the first output.
Four successive swaps of atom indices i and n−1−i, with i given by
0 through 3 modulo atom count, were also compared to the first write.
The pin and 4a80692d showed identical results. No inputs were dropped.

| Initial output | Unchanged by proposal | Changed by proposal |
| --- | ---: | ---: |
| Stable when rewritten | 3,337 | 609 |
| Unstable when rewritten | 473 | 580 |

On 4,999 inputs, rewrite differences fell from 1,053 to zero, and inputs
sensitive to the four swaps fell from 93 to zero. All IDCode round trips
passed. **1,189 first outputs change**, including 591 previously stable
under both checks. Stored SMILES text keys may therefore need regeneration.
Treating every aromatic double bond as a single in traversal would change
1,312 outputs. Giving both orders the higher preference on delocalized
aromatic bonds would change 2,033. The narrower low-weight option was
chosen to limit the impact.

A separate 1,370-input comparison included the 320 ring graphs, 384
substituted single rings, 128 substituted fused graphs, 528 linked pairs
with repetition from the 32 single rings starting with carbon, and ten
individual aromatic controls. Each graph was written, read and written
again, then challenged with five atom and bond reorderings. Affected
inputs fell from 437 to zero for rewriting and from 79 to zero for
reordering. Initial output changed in 790 cases. SMARTS and explicit
Kekulé strings remained identical to their original counterparts.
RDKit 2025.09.3 gave equal canonical isomeric strings before and after
for all 1,189 changed NCI rows and 790 changed synthetic rows. These
checks do not establish canonicality for arbitrary SMILES extensions.

## Verification

Targeted offline Maven passed 24 tests including `DativeStereoTest`.
A direct JUnit replay passed all nine new methods on 8b796f0e. Five
methods distinguish the proposal on that pin, 2026.12.2, 4a80692d and
a combined local build. The isolated candidate passed all nine corrected
checks on each. The standalone Java 8 example repeated the three-cycle
before correction and one spelling afterwards.

Both cherry-pick orders with the three dative proposals produced identical
source files. On the snapshot the combined build passed all 35 checks
across the two new classes and the earlier SMILES audit with its reviewed
prior changes and corrected naphthalene expectation. All 6,300 coordination
comparisons then preserved both text order and IDCode. The 210 combined
reaction checks also passed. No accepted evidence has been changed.
