# Reaction seeds, bond edits and drawing identity

[ReactionSeedTest](../validation/java/src/test/java/ReactionSeedTest.java)
exercises public methods of the [reaction package](https://github.com/Actelion/openchemlib/tree/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/reaction)
at the reference pin. These inputs test explicit graph correspondences.
They establish neither a chemical mechanism nor unique isotope origins.

## Seed propagation

`MoleculeAutoMapper.autoMap` accepts manually paired seeds of the same
element, removes automatic labels and extends the manual correspondence to
neighbours. Both sides are disconnected parts of a single molecule. The
active editor uses the [rule-enhanced reaction mapper](reaction-mapping.md).
Its commented call to the legacy mapper is not evidence of current usage.

- `seededRecursion` starts from a manual methyl pair in ethanol and
  acetaldehyde. Test both input orders. A stale automatic label 6 should
  be removed. Map the other carbons and then both oxygens, skipping
  reserved label 2. Copy and re-encode the graph to check structural
  identity separately from the exact manual and automatic map flags.
- `matchedFragments` reverses the order of F and O branches. Pair by
  element, require distinct paired labels and retain the manual seed.
- `incompatibleNeighbors` requires different elements and mismatched
  carbon-13 or oxygen-18 labels to remain unpaired. Removing the only
  automatic pair leaves no seed, even with identical molecules.
- `sparseSeed` varies only the label of the paired carbons of methanol
  and formaldehyde. Label 4 succeeds on the pin. Labels 5, 42 and 999
  cause an array bounds exception. For a second example reserve 1 and 42
  on two carbon pairs. The first available label for the oxygens is 2.

The proposed correction for **automap-001** keeps the reserved and handled
map numbers in sets. The partner array still uses atom indices. The paired
seed precondition is satisfied at every tested label. Neither renumbering
the existing seeds nor allocating memory proportional to the largest label
is required. Set entries add overhead for dense labels. Performance and
malformed seeds have not been assessed.

## Rule and record controls

`ruleTransitions` checks the six rule states by name, their finished and
unchanged flags, bond preview and mutation. Converting the terminal C–O
bond of ethanol to a double bond gives code `1 × 131072 + 2 × 4 + 2`.
Only bond 1 should be handled. Removal marks that bond for later deletion.
The C–C bond survives both edits. The CREATE state is checked separately
from bond generation, already characterized by transformer-001 in
[TransformationTest](../validation/java/src/test/java/TransformationTest.java).

`relativeBondOrder` shifts a single-or-double query to double-or-triple.
Order increases by one within the supported range. A triple bond must be
left intact and unhandled if this would exceed three. The matched atoms
are reversed and neighbour helpers are refreshed after each edit.

`arrowAndMapRemoval` checks the product direction and length of a 6 by 8
arrow before encoding, then the decoded object type and its retention when
`MCSReactionMapper.removeMapping` clears the copy. The original labels and
both bond orders must survive. Coordinate decoding is already tracked as
drawing-001 in [drawing controls](drawing-objects.md). See also the
[MCS reaction controls](mcs-reaction-mapping.md).

## Focused verification

Compile the class against JUnit standalone and the selected OCL JAR,
then run `java -ea -jar junit.jar execute -cp classes:ocl.jar -c ReactionSeedTest`.
The tracked assertions characterize the pin. A separate copy with
`PIN = false` requires mapping to complete on all four labels.

| Build | Characterization | Proposed contract |
| --- | --- | --- |
| Pin 8b796f0e | 7/7 twice | 6/7 |
| PR base 4a80692d | 7/7 | 6/7 |
| Combined e2f268c4 | 7/7 | 6/7 |
| PR base plus automap-001 | — | 7/7 |
| Combined plus automap-001 | — | 7/7 |

Only `sparseSeed` failed the unchanged builds under the proposed contract.
The Java 8 example threw at index 42 on all three and printed `42 1 42 1`
on both corrected builds. In a separate bounded-heap check, start fresh
copies of `CO.C=O`, `CO.CO` and `C=O.CO`, set atoms 0 and 2 to each
manual label 1 through 999 and `Integer.MAX_VALUE`, and call the same
mapper twice per input. Both corrected builds passed all 6,000 calls
under `-Xmx128m`. Oxygen labels were 1 unless reserved, then 2. Both
manual labels and all four flags were checked after each call.
