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

## Follow-up with different starting atoms

For each IDCode retain the first line of `first.tsv` in encounter order.
Parse its SMILES with RDKit 2025.09.3. Emit `Chem.MolToSmiles(mol)`
followed by `Chem.MolToSmiles(mol, canonical=False, rootedAtAtom=mol.GetNumAtoms()-1)`.
Use one ASCII SMILES per line with LF terminators. Pipe these through
the same probe twice and require the first and fourth columns to equal
the submitted string and the original class IDCode respectively.

All 66,654 rows passed. There were 56,432 distinct strings and 66,274
rows differed from the corresponding original spelling. Both captures
matched. This tests alternative traversals of the same 33,327 graphs.

| SHA-256 | File |
|---|---|
| `10bfe4267f5b41e5da24135154740508756e23c5314301c9ff93e172b0ee9681` | Rewritten input |
| `2aaec4f22fdafcf30b9c648d67128d938a55d145c8c74d9df77d78921c11b782` | Java TSV |

## Independent check of input streams

After running this suite and the [stereochemical chains](stereo-chains.md),
run `python3 scripts/corpus_order.py`. For the extended RDKit runs append
`--full`. The [checker](../scripts/corpus_order.py) uses successive
integer divisions by five or six to reconstruct the expected traversal
at every position. It compares each input and Java row with that string
and verifies both capture digests and the generating sources. Seven
controls include joint omissions that leave an equivalent representative.
The [full report](../reports/corpus-order.json) covers 488,250 ring
traversals and 47,988 stereo records.
