# Substituted single rings

After setup, run `python3 scripts/ring_corpus.py` for the 19,500 inputs
through size six in regular CI. With the [comparison environment](chains.md)
the scheduled run reproduces the [full summary](../reports/ring-corpus.json).

```sh
.cache/comparison/bin/python scripts/ring_corpus.py --max-size 8 --rdkit
```

The [generator](../scripts/ring_corpus.py) enumerates every word over
C, N, O, C(C) and N(C) in that order. Each site is on the unique cycle,
with parentheses indicating a terminal methyl. All bonds are single and
all atoms neutral. The generated SMILES is the case ID. There are no
filters or exclusions. This development set makes no claim about
stability, stereochemistry or prevalence in real compounds.

The [probe](../validation/regression/RingCorpus.java) writes ASCII TSV in
input order with the SMILES, atom labels including implicit H and smallest
ring size, sorted edges with zero-based endpoints and ring size, and IDCode.
Two JVMs (512 MiB each, 600 seconds each) produced identical files in
`reports/local/rings-8`. The generator independently predicts each edge
and atom, subtracting degree from neutral valence. Cycle members have
ring size n and pendant atoms and bonds have ring size zero.

Any graph isomorphism must map the unique cycle onto itself. Rotation
and reversal therefore exhaust its symmetries. Each distinct word up to
these operations must correspond to exactly one IDCode and exactly one
RDKit 2025.09.3 canonical SMILES, in both directions. As a separate count
check, a symmetry with k permutation cycles fixes 5^k words. Averaging
over the 2n symmetries gives the expected number of classes.

| Size | Traversals | Classes |
|---|---:|---:|
| 3 | 125 | 35 |
| 4 | 625 | 120 |
| 5 | 3,125 | 377 |
| 6 | 15,625 | 1,505 |
| 7 | 78,125 | 5,895 |
| 8 | 390,625 | 25,395 |
| Total | 488,250 | 33,327 |

No splits, collisions or graph discrepancies appeared. Seven corrupt
controls were rejected. Fused rings and aromaticity require separate checks.
