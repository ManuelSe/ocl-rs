# Nested ligand exchanges and stereo identity

## Independent partition

Start at I–C(F) and attach two arms. Each arm is C(Br) bearing two
CH(X)CH₃ groups. X is F or Cl independently at each of the four tips.
Mark the central carbon, both arm carbons and all four tip carbons
with @ or @@, giving 2⁷ × 2⁴ = 2,048 input SMILES.

Iodine fixes the root. The only possible exchanges are the two arms
and the two tips within either arm. Swapping a pair and inverting
the marker at its parent leaves the same structure. Write each tip
as its halogen and its marker. At each internal site, record the
ordered pair of children, reversing the pair for @@. This removes
the internal marker without losing information. Identical children
make their parent's marker redundant. Different children preserve
both orders. The resulting four-position word has 4⁴ = 256 values,
each reached by eight inputs.

Reflection inverts the tip markers and reverses the four-position
word. Its first two tips determine the last two if a molecule is to
equal its mirror. Expect 16 meso structures and 120 enantiomer pairs.
This argument concerns identity and symmetry. It does not assign
absolute CIP descriptors or predict energies.

## Geometry-independent checks

Run `python3 scripts/branched_stereo.py` after setup. For the second
toolkit use `.cache/comparison/bin/python scripts/branched_stereo.py --rdkit`.
The [generator](../scripts/branched_stereo.py) reuses the
[acyclic Java reader](../validation/regression/OddChains.java).
For both the original and the decoded molecule, check all elements,
hydrogen counts, bonds, stereo flags, chirality class and parities.
Count inversions of mapped neighbour indices with implicit H last
to calculate the expected reported parity. A site with identical
children has no parity. Check both directions between the mathematical
partition and IDCode, including stability on decode and re-encoding.
The optional RDKit run checks the same partition independently using
canonical isomeric SMILES.

## Results

Both pin runs, release 2026.12.2, parent 4a80692d and combined
tree d8e31453 produced identical captures. SHA-256 was
`a08c60254be5e0c4ab5c2bce028aedb35abb79a219a62882b452d38151ed7a3b`.
All 2,048 inputs, 256 identities and 16 meso structures agreed.
RDKit 2025.09.3 reproduced the 256 classes. Twelve altered cases
were rejected, including split and colliding IDs, an invalid atom
map, changed connectivity, incorrect chirality and extra records.
The evidence is local and development-only. Unknown or relative
stereo and cyclic arms are outside this panel.
