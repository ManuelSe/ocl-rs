# NCI graph after canonical decoding

A stable IDCode alone cannot rule out a change that was already lost
during encoding. Compare the decoded graph to the atoms, formal charges
and bonds [read from the original SMILES](nci-edges.md), using the
canonical mapping to identify corresponding sites. Record literal bond
changes before testing whether their locations preserve local valence.

## Result

In the [development panel](../reports/nci-round-trip.json), all 4,999
graphs retained the 82,157 atoms and 84,488 connections. Atomic numbers,
charges, mass labels, radical flags, implicit hydrogen counts and
aromatic flags agreed on corresponding sites. The bond order changed
on 5,950 aromatic bonds. No other order or aromatic flag changed.

| Alternating cycles per record | Records |
| ---: | ---: |
| 0 | 4,083 |
| 1 | 852 |
| 2 | 58 |
| 3 | 5 |
| 6 | 1 |

The changed bonds form 985 cycles of length six and four of length ten.
Every affected site has one incident single bond becoming double and
one double becoming single. Thus the sum of incident orders is preserved
at every atom. This is consistent with choosing another Kekulé assignment.
The ten-edge count describes the exchanged path. It need not correspond
to one ring in a smallest ring set.

## Table permutations

For each of the 4,999 records also reverse the atom table alone, the
bond table alone and both tables on separate copies. For each changed
table of size n, position i must move to n−1−i. Check elements and
formal charges, both endpoint indices in their original orientation,
and bond types before regenerating helpers. In all 14,997 comparisons
the IDCode stayed unchanged. Some permutations of equivalent sites
are indistinguishable. The comparison includes all records.

## Method

The [Java probe](../validation/differential/NciRoundTrip.java) checks
both directions of the atom map. Equal bond counts and unique target
edges establish a bijection. It reads each IDCode with and without
generated coordinates. Re-encoding is checked only with coordinates.
The IDCodeParser constructor documents limitations on stereo information
without them. An initial attempt to re-encode in that mode returned null.
Both modes are required to preserve all listed graph fields.

The [comparison](../scripts/nci_round_trip.py) uses a restricted reader
for this fixed development set. It rejects changed endpoints or raw
bond orders against the input text. For the decoded graph, require
each changed bond to be aromatic in both graphs and the order change
to be between one and two. Each vertex of the difference graph must
have exactly one positive and one negative incident difference. Count
connected components only after these checks. This condition is a
description of this panel. Other aromatic systems could redistribute
bond orders along more complex paths.

Repeat in reverse input order with two processors after a forward
pass with one. Both coordinate settings and both orders must give the
same observations after restoring order. The [controls](../scripts/test_nci_round_trip.py)
exercise independent graphs and reject label, charge, endpoint, order,
record, nonaromatic and unbalanced changes. This check does not certify
stereo, coordinates, chemical validity or the holdout.

## Reproduction

Use the pinned build and the local files from [the NCI comparison](chains.md#nci-development-panel).
The comparator writes only aggregates and provenance to its report.

```sh
python3 scripts/test_nci_round_trip.py
python3 scripts/nci_round_trip.py
cmp reports/local/nci/round-trip.json reports/nci-round-trip.json
```
