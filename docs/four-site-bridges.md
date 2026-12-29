# Three equal bridges with four internal atoms each

The [smaller panel](bridges.md) covers a range of path lengths and
isotopes. Here all three paths have five single bonds. Each of the two
degree-three junctions is C or N. Every internal site is C, N or O.
All sites are neutral, with implicit hydrogen and no stereochemical
assignment. The 4 × 3¹² = 2,125,764 words are an exhaustive synthetic
development set for this graph. They include chemically unstable
possibilities and supply no evidence about prevalence or feasibility.

## Predictions

Use the first two letters for the junctions. Read three groups of four
from left to right between them. Every cycle traverses two paths, so
the smallest cycle at every atom and bond has size ten. Subtract three
or two incident bonds from valences 4, 3 and 2 for H counts.

Only the junctions have degree three. An isomorphism can permute the
three paths and exchange the two junctions. Exchanging the junctions
reverses all paths together. There are 81 distinct internal words and
T = C(83,3) = 91,881 unordered triples with repetitions. The number
of triples fixed by simultaneous reversal is F = C(11,3) + 9 × 36
= 489. These contain either three of nine palindromes, or one palindrome
and one of 36 nonpalindromic pairs. The two mixed junction orders
together give T classes. Each equal junction choice gives (T + F)/2.
The expected total is 2T + F = 184,251.

## Pinned results

The [probe](../validation/regression/FourSiteBridges.java) uses
Canonizer.NEGLECT_ANY_STEREO_INFORMATION. Both construction orders
produced the same mapped H counts and IDCodes, even with endpoints,
atom numbering and bond insertion reversed. The [comparator](../scripts/bridge_corpus.py)
checked every word for both splits of one class and collisions between
classes. The [Java report](../reports/bridge-corpus.json) records a
complete match. No input was dropped.

| Assignments per class | Classes |
| ---: | ---: |
| 1 | 18 |
| 2 | 153 |
| 3 | 144 |
| 6 | 13,704 |
| 12 | 170,232 |

A [separate parser check](../scripts/bridge_rdkit.py) writes a SMILES
with two closures at the first junction. It reads two arms in reverse
and checks the corresponding element and H count at each atom using
RDKit 2025.09.3. All 184,251 representatives were accepted with distinct
canonical SMILES. The [external report](../reports/bridge-rdkit.json)
records the stream digest and all 27 H totals. The totals are symmetric
because complementing both junction labels and exchanging C and O on
each path maps H to 26 − H.

## Reproduction

After setup use the comparison environment in [chains](chains.md).

```sh
python3 scripts/test_bridge_corpus.py
python3 scripts/bridge_corpus.py
cmp reports/bridge-corpus.json reports/local/bridge-corpus.json
.cache/comparison/bin/python scripts/bridge_rdkit.py
cmp reports/bridge-rdkit.json reports/local/bridge-rdkit.json
```

The generator stores the ASCII words and both captures in reports/local/bridges.
Allow about 265 MiB. The tests exercise all twelve relabelings of a
nonsymmetric example. They reject an independent single-path reversal,
incorrect H counts, splits, collisions, duplicate keys, empty IDs, extra
rows and truncation. Passing the class comparison alone cannot rule
out a consistent interchange of entire classes. A separate reviewer
decoded every class, explicitly walked both orientations and all six
path permutations and consumed every input once. Building RDKit graphs
from the decoded adjacency reproduced the external digest. This review
does not settle release approval.

## Replaying the independent graph audit

The [decoder](../validation/regression/BridgeDecoder.java) reads each
distinct ID once, without using any original numbering. It checks
charge, isotope, radicals, bond type and fragment status after preparing
ring helpers. The [audit](../scripts/bridge_decode.py) identifies the two
junctions from adjacency alone. It walks each arm, rejects repeated sites
and enumerates all twelve permutations explicitly. Remove every input
from the set for its own decoded ID and require all sets to end empty.

For an independent hydrogen histogram, count fixed labelings of each
of the twelve permutations. A permutation cycle of length k can only
receive one label. It contributes a factor 1 + xᵏ on the junctions
or 1 + xᵏ + x²ᵏ on the arms. Average the products over all permutations.
The coefficient of xⁿ must equal the number of classes with n hydrogens.

```sh
python3 scripts/test_bridge_decode.py
.cache/comparison/bin/python scripts/bridge_decode.py
cmp reports/bridge-decode.json reports/local/bridge-decode.json
```

Both drivers now verify the complete Java capture digest before
comparison. The [decoder report](../reports/bridge-decode.json)
reproduces the reviewed adjacency digest and independently reconstructs
the same canonical SMILES digest from decoded bonds. The three control
tests include unequal path lengths despite correct degrees, a substituted
junction, duplicate edges and complete histogram symmetry.
