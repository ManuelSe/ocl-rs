# Fragment pharmacophore-tree search

FragmentTreeSearchTest covers the public building block, reaction helper,
tree generator and FragmentPTreeSearch APIs. All reaction libraries and
query structures are synthetic. Inputs use the four marker elements U,
Np, Pu and Am, with paired connector orders. The returned strings contain
a product IDCode, building block IDs and a reaction ID separated by four
underscores. An IDCode comparison is made against a separately specified
product graph.

## Reference checks

- Selecting C or N for the first part and CO or CN for the second gives
  the four products CCO, CCN, NCO and NCN. Their identities survive
  input reordering. The panel checks the top hit, descending scores,
  repeated search, getHits, removal and restoration of a secondary
  candidate and two different choices yielding the same product.
  The three-part case joins C, CO and C using two distinct connectors.
- Two manually constructed query features each have unit size and
  volume. One pair is identical. The other pair shares one of two
  equally weighted chemical features, giving Dice similarity 2/3.
  With the 0.7 chemical weight, the total similarity is
  (1 + 0.3 + 0.7 × 2/3) / 2 = 53/60. The score is compared within
  1e-12, then the same library is tested on both sides of the cutoff.
  A second comparison uses generated trees for ethanol and ethylamine.
  The direct subtree test checks the matched node indices, repeated
  calculation, linker ID, synthon identity and further matches.
- Minimal structures retain the shortest path between each pair of
  connectors. An entire linear path retains its original graph. A
  partial copy that removes a branch is marked as a fragment by OCL.
  A single connector retains its directly attached atom.
- C and O joined through matching double-bond connectors must yield
  formaldehyde. Neighbor, ring and CIP preparation give the same result.
  Explicit hydrogen tracking checks atom identity in the assembled
  ethanol product. The separate ring tests distinguish a pre-existing
  cyclopropyl group from an oxetane closed by two new bonds.
- For the ring generator, two complete paths are compared with two
  branched paths that need trimming. One remaining linker per side
  suffices to represent the closure. The full four-membered ring size
  is assigned to one tree and the other contributes a zero-size node.
  A methyl-substituted case checks the subsequent product search.

## Observations awaiting review

| ID | Test | Observation and candidate |
| --- | --- | --- |
| fragsearch-001 | slotOrder | The same product, reactants and reaction appear under two or four traversal orders. Write IDs in library slot order solely when building the hit key. |
| fragsearch-002 | cutoff | The final map includes scores below the requested cutoff. Keep the pruning buffer and require a strictly higher final score as documented. |
| fragsearch-003 | longPaths | A 50-bond path needs 51 positions. At greater distances only the two markers survive. Size the path and search depth from the molecule. |
| fragsearch-004 | hydrogenMap | A map operation on an unused stream leaves the explicit hydrogen and oxygen interchanged. Apply the computed permutation to the stored atom indices. |
| fragsearch-005 | mixedRings | Every ring is reported when the total count changes. Identify new rings by new bonds, account for bond reordering and use consistent filtered indices for both maps. |
| fragsearch-006 | reuse | A removed building block remains searchable. Clear the old linker lookup before repopulating the search table. |
| fragsearch-007 | ringGeneration | Untrimmed generic paths lack the fragment flag required by SSSearcher. A query copy with this flag set recovers both missing trees. |
| fragsearch-008 | coldInput | Freshly constructed inputs produce a zero-order C–O connection instead of a carbonyl. Prepare neighbors before reading connector bond orders. |

The role-order change affects stored string keys. Consumers should
regenerate or normalize reversed keys using the original library slots.
Two different building block choices must remain distinguishable even
when they give the same product. The cutoff change excludes equality
and all scores in the previous acceptance buffer. Rebuild affected
minimal structures, reaction maps and cached synthon trees from the
original inputs. On the pin, the whole-path test produces two diagnostic
messages from the generator before returning null for both trees.

## Scope and limitations

The fragment search uses heuristic pruning and assembles scores from
matched subtrees. No exhaustive recall guarantee is assumed. In the
unbranched oxetane case, after tree generation is repaired, the size-zero
subtree is pruned at a 0.4 cutoff. At 0.1 the product is found. The
substituted oxetane is found at 0.7. These checks distinguish candidate
pruning from returning an accepted score below the requested cutoff.
A one-node query has no edge to cut and is outside the recall checks.
Library edits retain the original reaction topology. Empty pools,
unpaired markers, multiple competing shortest paths, macrocycle
perception and arbitrary changes of reaction rules remain untested.

## Supplemental verification

The three builds are pin 8b796f0e, 2026.12.2 and 2026.12.3-SNAPSHOT at
4a80692d. Each isolated patch changes only its own challenge. Reversing
patch order gives identical sources. The combined expectations were
also checked alongside the earlier pharmacophore-tree and synthon
assembly corrections. All eight fenced examples ran on the original,
isolated and combined variants of each build, for 72 runs.

The supplemental survey used these 12 query graphs.

```text
CC CO CCO CCN CCC CCCO CCOC NCCC CC(=O)N CCC(C)O CCCCC COCCN
```

At cutoffs 0.01, 0.35, 0.60, 0.85 and 0.95, each query was tested on
three libraries. Each line below represents a library, with slots
separated by vertical bars.

```text
C[U] N[U] O[U] CC[U] | [U]CO [U]CN [U]CC [U]OC
C[Np] N[Np] | [Np]CC [Np]CO [Np]CN
C[U] N[U] | [U]CO[Np] [U]CC[Np] | [Np]C [Np]N
```

Per build the 180 searches produced 2,508 entries. Grouping by product
and role-ordered IDs within each search produced 1,049 combinations.
The ordering correction retained all 1,049 highest scores exactly.
The cutoff correction excluded 76 combinations. Together the changes
retained all 973 qualifying keys and their best scores. A separate
reused-ID example retained both x/y and y/x assignments to the same
product. Supplemental corrected cases covered 90 connector path lengths,
333 mapped atoms including isotopes, and 27 ring closures with varying
numbers of explicit hydrogens. Repeating the hydrogen mapping probe
after invalidation and preparation at six helper levels confirmed that
additional caller-side helpers do not repair the stale indices.

Focused JaCoCo on the pinned tests covered 228/233 lines of
FragmentPTreeSearch, 221/239 of FragmentMatchSearch, 136/136 of
PharmTreeSynthonReactionHelper, 51/51 of PharmTreeSynthon and 189/191
of SynthonPharmTreeGenerator. Large-library pruning and recursive
matching remain partial.
