# Odd chains and pseudoasymmetric centers

Run `python3 scripts/odd_chains.py` for 7,998 inputs after setup. The
scheduled job uses the [comparison environment](chains.md) to regenerate
the [seven-site report](../reports/stereo-odd.json).

```sh
.cache/comparison/bin/python scripts/odd_chains.py --max-sites 7 --rdkit
```

## Predictions

Extend the [even-chain generator](stereo-chains.md) to an odd number n
of tagged CHX groups between two methyl termini. Each site carries one
of F, Cl or Br and one of two orientations. Only the middle site can
have two arms of the same length.

A chain can be read backwards by reversing the word and inverting each
tag. This operation cannot fix a word because the center tag must change.
The 6ⁿ inputs therefore yield 6ⁿ/2 classes. A mirror inverts the tags
without reversing the word. It has the same identity precisely for a
palindrome, with the same halogen and tag at paired positions. This gives
3 × 6^((n−1)/2) achiral classes.

To compare arms, read both outwards. Reverse the left half and invert its
tags. If it equals the right half, the middle marker is redundant. In this
case reversal already exchanges the two possible center tags. This gives
the same **count** as the achiral test by a different relation. The sets
are disjoint for n greater than one.

* In `C[C@H](F)[C@H](F)[C@@H](F)C` the arms are identical. The center
  is unmarked after parsing and the molecule is chiral.
* In `C[C@H](F)[C@H](F)[C@H](F)C` the arms are enantiomorphic. The center
  matters and the molecule is meso. Flipping just the center yields a
  distinct meso identity. This check does not assign lowercase CIP labels.

| Sites | Inputs | Classes | Achiral | Redundant center |
|---:|---:|---:|---:|---:|
| 1 | 6 | 3 | 3 | 3 |
| 3 | 216 | 108 | 18 | 18 |
| 5 | 7,776 | 3,888 | 108 | 108 |
| 7 | 279,936 | 139,968 | 648 | 648 |
| Total | 287,934 | 143,967 | 777 | 777 |

## Checks

The [probe](../validation/regression/OddChains.java) records each atom,
bond, local parity, center flag, chirality category and identity before
and after decoding. The [comparator](../scripts/odd_chains.py) predicts
parity in predecessor, halogen, successor, implicit H order. For decoded
atoms adjust by the sign of the permutation into increasing atom indices.
Check a bijection of the atom map and require absolute groups and no OCL
pseudo parity flags. The chirality categories are nonchiral at one site,
meso on longer palindromes and known enantiomer otherwise.

Require one-to-one correspondence of the predicted partition with both
OCL IDCodes and RDKit canonical isomeric SMILES. Two JVMs must produce
byte-identical captures. Corrupt each of the fourteen recorded fields
and challenge four incorrect identity relations separately. This synthetic
family excludes unspecified stereochemistry and equivalent ring paths.

## Omitted middle configuration

Run `python3 scripts/unknown_centers.py` for chains through five
sites. The extended comparison uses the same [environment](chains.md).

```sh
.cache/comparison/bin/python scripts/unknown_centers.py --rdkit --max-sites 7
```

For each pair of fully oriented chains differing at the middle site,
write a third SMILES with that site unmarked. Use the **set of possible
fully assigned identities** as its key. A reversal inverts the markers
and reverses their order. If both arms are identical when read outwards,
reversing the chain changes only the middle marker. The two completions
are then the same class. Otherwise two distinct completions are possible
and the unmarked input must have a third identity. This includes the
case of mirror-related arms. The test assigns no stereoisomer ratios.

There are three choices of central halogen and six choices at each
position on the left. For each such choice there is exactly one right
arm making the central marker redundant. The other unmarked inputs
come in reversal pairs. With n sites this predicts 6ⁿ/2 assigned
classes plus half the number in the last column below.

| Sites | Input triples | Redundant marker | Distinct completions |
| ---: | ---: | ---: | ---: |
| 1 | 3 | 3 | 0 |
| 3 | 108 | 18 | 90 |
| 5 | 3,888 | 108 | 3,780 |
| 7 | 139,968 | 648 | 139,320 |

Both pin JVMs produced the same 431,901 rows, SHA-256
`74c7f4a0f965649e561f8566e6b8111a3c8dcbe11864daa49ad3a323d09e861d`.
The 215,562 predicted classes matched both IDCode and RDKit 2025.09.3
isomeric SMILES partitions. The reader checks the mapped graph, hydrogens,
center flags, ordered parity and IDCode on decoding. At a distinct unmarked
center the expected parity is unknown. Chirality category zero is checked
as an OCL convention. Each field was corrupted once on an unmarked
three-site example. Replacing unknown parity with absent, first or second
parity before or after decoding was also rejected, for 20 controls.
Multiple missing assignments and ring paths remain outside this family.
