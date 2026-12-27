# Absolute stereochemistry on substituted rings

Run `python3 scripts/stereo_rings.py` after setup for 4,272 inputs.
The scheduled comparison uses the [RDKit environment](chains.md) to
reproduce the [seven-site report](../reports/stereo-rings.json).

```sh
.cache/comparison/bin/python scripts/stereo_rings.py --max-sites 7 --rdkit
```

The [generator](../scripts/stereo_rings.py) builds neutral single rings
with one F, Cl or Br and one implicit H on every carbon. Retain only
constitutional words with no reflection symmetry, so the two paths
around the ring can be distinguished at each site. This restriction is
applied before any software under test is called. Rotational symmetry
is permitted. Enumerate both parities independently at each site.
These are graph tests, without a claim of chemical stability.

## Independent predictions

Use predecessor, halogen, successor and H as the local order. In SMILES
the first center places the H first and the final center references the
ring closure before the branch. Both are odd permutations, so reverse
the tag at each of those two positions. For the [Java probe](../validation/regression/StereoRings.java),
translate to increasing atom index by counting inversions among the three
explicit neighbors. H remains last. Repeat after decoding with the
permutation from original atoms to canonical positions. Check charges,
single bonds, nonaromaticity, ring sizes, degrees through exact edge lists,
implicit H, halogen identity, local parities and re-encoded IDCode.
Require absolute ESR groups, genuine stereocenter flags on the ring
carbons and no pseudo parities. The three-site F, Cl, Br input is
frozen as a literal to detect a global reversal of the tag convention.

An isomorphism of these graphs must preserve the unique cycle. Rotate the
ordered word or reverse it and invert all signs. Require a bijection
between these orbits and Java IDCodes, and independently between orbits
and RDKit canonical isomeric SMILES. For a second count, enumerate
position permutations preserving the constitutional labels. A rotation
by j sites has gcd(n, j) cycles. Each cycle permits two constant sign
assignments. For a rotation followed by global inversion, signs must
alternate on every cycle, which is possible only for even cycle lengths.
Divide each sum by 2n. Reflections contribute zero by construction.

| Sites | Inputs | Classes | Mirror-invariant classes |
|---:|---:|---:|---:|
| 3 | 48 | 8 | 0 |
| 4 | 384 | 48 | 0 |
| 5 | 3,840 | 384 | 0 |
| 6 | 28,800 | 2,404 | 4 |
| 7 | 209,664 | 14,976 | 0 |
| 8 | 1,370,112 | 85,656 | 24 |
| Total | 1,612,848 | 103,476 | 28 |

For the [extended local report](../reports/stereo-rings-8.json) use
`--max-sites 8 --rdkit` in the same environment. Scheduled runs stop
at seven sites (242,736 inputs, 17,820 classes).

Two fresh JVMs produced byte-identical records. All thirteen corrupt
controls were rejected. All 28 mirror-invariant classes are
predicted by symmetry. The partition comparison does not read the
molecule-level chirality flag. The separate [inversion study](inversion-rings.md)
checks the flag and V2000 import behavior.
