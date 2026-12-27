# Mapped bond transformations

TransformationTest uses a single fully mapped reactant and product, both
marked as fragments. Each rule is constructed with the helper arrays
requested by Transformer. The input to setMolecule is an ordinary molecule.
Use a fresh copy when applying a match. Compare endpoints, order and the
entire sorted preview. The bond code is reconstructed independently from
the smaller endpoint, larger endpoint and order in fields of 15, 15 and 2
bits respectively. Tests cover only small indices and orders zero to three.

- **transformer-001**. The physical C–N order given by the product must
  appear in the new bond. All three new bond types currently become zero.
  Compare with alcohol oxidation, which produces the existing crossed
  double convention, and an explicit cleavage. The preview is checked
  without changing the source bonds.
- **transformer-002**. A three-atom ring must contain the closing bond.
  Reorder the product and reverse the target. The pin interprets product
  indices as reactant indices. A reordering can select an existing edge.
  The proposed endpoint lookup assumes unique mappings and rejects a
  missing partner. Invalid mapping policy remains open.
- **transformer-003**. Oxidation of a tertiary alcohol carbon to a carbonyl
  would exceed carbon valence. Methanol in the same target is a valid
  later site. Filtering after early termination misses it. An existence
  search stores no match, so the pin returns zero even on methanol.
  Joining an already bonded pair also predicts a duplicate edge absent
  from the product. Test applicability before counting and retain a match
  on existence. The proposed protected SSSearcher callback accepts all
  ordinary mappings by default. Its API and per-match cost require review.
- **transformer-004**. TransformerRule comparison uses the unordered map
  pair across both sides. Equal pairs must also work as hash keys, and
  comparison with null or another type must be false. The change leaves
  the original ordering intact.

## Additional permutation check

The local sweep independently permuted the three atoms of a C–N–O chain,
its cyclic product and a target chain. The labels were 9, 10 and 11.
Check all six search modes with cold and CIP-warmed inputs. Across 2,592
trials per build, the pin and snapshot each missed 432 matches, selected
the wrong endpoints 1,440 times and created a zero-type bond in the other
720. Preview failed for every returned match. The first proposed filter
also rejected reordered products in isolation. Checking the map pair
directly removed that additional dependency. All three creation and
selection changes are needed for full agreement.

This checks graph operations. It provides no synthetic feasibility
assessment. Ambiguous product query orders, relative order changes,
unmapped partners, stereochemical outcomes and large indices still need
separate coverage.
