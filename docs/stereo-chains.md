# Stereochemical identity on substituted chains

Run `python3 scripts/stereo_chains.py` after setup. CI checks 1,332 inputs
through four sites. The scheduled comparison uses the
[RDKit environment](chains.md) and reproduces the [full report](../reports/stereo-chains.json).

```sh
.cache/comparison/bin/python scripts/stereo_chains.py --max-sites 6 --rdkit
```

## Counting configurations

The [generator](../scripts/stereo_chains.py) places n consecutive CHX
sites between two methyl groups. X is F, Cl or Br. Choose either @ or @@
at each site with the halogen written as the branch. Keep every resulting
SMILES as a separate case. With even n the two carbon paths at each site
have different lengths, so each carbon has four different ligands.
The backbone order can only be preserved or reversed by an isomorphism.

Reversing traversal exchanges the incoming and outgoing carbon neighbors.
Invert every marker when reversing the sequence. Of the 6^n words,
6^(n/2) are fixed by this operation because their first halves determine
their second halves. The number of classes is (6^n + 6^(n/2))/2.

Reflection alone inverts all markers. For a reflected molecule to have
the original identity, reversing its traversal must recover the original
word. Thus the original word must be a palindrome, including both marker
and halogen. The 6^(n/2) palindromes pair off under marker inversion,
giving 6^(n/2)/2 meso classes. For example, `C[C@H](F)[C@H](F)C`
is meso. The forms with opposite markers comprise a mirror pair.

| Sites | Inputs | Classes | Meso |
|---|---:|---:|---:|
| 2 | 36 | 21 | 3 |
| 4 | 1,296 | 666 | 18 |
| 6 | 46,656 | 23,436 | 108 |
| Total | 47,988 | 24,123 | 129 |

## Evidence and limits

The [single-bond graph probe](../validation/regression/RingCorpus.java)
ran in two separate JVMs with 512 MiB heaps and 300 second limits.
The two TSV captures under `reports/local/stereo-chains-6` matched
byte for byte. The generator checks input order, atom labels, implicit
hydrogens, zero ring sizes and every edge. Both IDCodes and RDKit
2025.09.3 canonical isomeric SMILES matched the predicted classes
one-to-one. No input was excluded.

Four controls reject loss of a single inversion, merging enantiomers,
splitting a correctly reversed chain and retaining a mixed chain's
identity after reversing without inverting the markers. This development
panel checks relative identity. It cannot establish absolute CIP labels,
pseudoasymmetry or correctness for unspecified stereochemistry.

## Explicit hydrogen challenge

For each input in enumeration order, change only the first site.
If its original token is `[C@H](X)`, submit the three replacements
below in order. For `[C@@H](X)` interchange @ and @@ throughout.

| Replacement | Required identity |
|---|---|
| `[C@]([H])(X)` | Original |
| `[C@@](X)([H])` | Original |
| `[C@](X)([H])` | Entry with the first site inverted |

The implicit H is last among the neighbors. Moving it past two neighbors
preserves parity. Moving it past one changes parity. Flipping only this
one site must change identity because it changes the parity of the
number of @@ markers, which reversal preserves for even n.

The two fresh Java captures matched on all 143,964 rows. Every IDCode
matched its predicted reference. RDKit canonical SMILES on the explicit
inputs gave the same partition into 24,123 classes. Use ASCII with LF
terminators and the same Java probe as above. The SHA-256 digests were
`537737edf6a32ead6450a5efc04622998d53095b373375e11060094f55faa997`
for input and
`e479720226e93a294651d8df2810ba91bf2df285b76fc13a1ff90386003d0445`
for output. This was a separate local check.

## Partially assigned chains

Use `python3 scripts/partial_chains.py` for the two- and four-site
comparison. The larger development run also checks a second toolkit.

```sh
.cache/comparison/bin/python scripts/partial_chains.py --max-sites 6 --rdkit
```

Leave any subset of sites unmarked. Every site still has four different
ligands because the chain lengths differ. Reversal moves an unknown marker
with its carbon. Each assigned marker changes orientation. For n sites
and m omissions, there are C(n,m) × 3ᵐ × 6ⁿ⁻ᵐ inputs. A reversal can fix
a word only for even m. Then the first half fixes the second and there
are C(n/2,m/2) × 3ᵐᐟ² × 6⁽ⁿ⁻ᵐ⁾ᐟ² fixed words. Add fixed and total
counts and halve the sum.

| Sites | 0 missing | 1 | 2 | 3 | 4 | 5 | 6 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 21 | 18 | 6 | | | | |
| 4 | 666 | 1,296 | 990 | 324 | 45 | | |
| 6 | 23,436 | 69,984 | 87,642 | 58,320 | 21,951 | 4,374 | 378 |

The 538,083 inputs gave 269,451 classes in the exact partition, OCL
IDCodes and RDKit 2025.09.3 isomeric SMILES. Two JVM runs agreed byte
for byte with SHA-256 `f85bda7e02e4b07e78afe0af4cf3d574b432fa6f8e193e1a200264602529a8bd`.
Graph, hydrogens, unknown and assigned parity, center flags and OCL
chirality categories were checked in original and decoded order. Four
controls were rejected on the fluorine/chlorine chain with one unknown.
The unknown was filled each way, moved to the other site or accompanied
by a second unknown. These are partial specification tests. The
distribution of products in a physical mixture is outside their scope.
