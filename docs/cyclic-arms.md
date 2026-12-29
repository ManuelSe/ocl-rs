# Canonical identity with two cyclic ligands

## Independent count

Join iodine, bromine and two saturated cyclic ligands to a central
carbon. Each ring has five or six carbons. Starting at the attachment
carbon, number the ring from zero with F at position 1 and Cl at
position 3. The three substituted ring carbons carry independent signs.
The position of F fixes the forward direction because only one of the
two immediate neighbors bears F. No internal ring reflection preserves
the labeled graph with the attachment point fixed.

An arm has 16 possible labels, with the ring size followed by three
bits. For the central marker @ use the two arm labels in order. For @@
exchange them. This gives 16 × 16 = 256 configurations. An equal pair
leaves the central sign redundant. Each arm can be traversed in either
direction by inverting the three markers on that arm. This produces
eight SMILES per identity, including the two possible central markers.
In a mirror image, complement the three bits within each label and
exchange the two labels. The first arm now determines the only second
arm that makes a meso configuration. There are 16 such configurations
and 120 distinct enantiomer pairs.

## Checks

Run `python3 scripts/cyclic_arms.py` after setup. The optional comparison
uses `.cache/comparison/bin/python scripts/cyclic_arms.py --rdkit`.
The driver builds its own atom and edge records, including ring sizes.
At the attachment site the ring closure occupies the second neighbor
slot after the incoming bond. The implicit hydrogen is last.
Permutation parity in each atom numbering determines the expected
reported parity. The decoded molecule must preserve all these relations.

The pin gave identical bytes twice. Release 2026.12.2, parent 4a80692d
and integrated tree 961e92c0 gave the same ordered TSV, SHA-256
`dc3375d2194cc4b93b1904a5078ef91f08f0d6653f2b5f5f82e31831d77f0d0a`.
All 2,048 records agreed with the predicted classes and mirror status.
RDKit 2025.09.3 also induced the predicted partition. Ten altered
records were rejected, including a split and a collision.
The shared Java reader still requires a tree edge count by default.
The acyclic reruns passed 2,048 branched inputs and 7,998 odd chains
with up to five sites. Relative stereochemistry, fused rings and
physically accessible conformations remain outside this panel.
