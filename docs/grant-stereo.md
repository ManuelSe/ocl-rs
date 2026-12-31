# Local configurations in patent reaction SMILES

[Daniel Lowe's grant records](https://doi.org/10.6084/m9.figshare.5104873.v1)
contain text-mined reactions and assigned atom maps. The provider warns
that duplicates and mapping mistakes occur. The question here is whether
the stereochemical meaning of **the written record** survives reading
and writing. A map change in a patent is no evidence of a reaction
mechanism. This experiment makes no prediction about yield or products.

## Source and partition

Use [Figshare file 8664379](https://ndownloader.figshare.com/files/8664379),
the grant SMILES archive for 1976 through September 2016. The 75,191,394
bytes matched the provider checksum and SHA-256
`d10f8ecb013d3f7bc85abdf6a8c5da8a7dd992931c1fda5db14fbd764343bc4e`.
The [selector](../scripts/grant_stereo.py) checks the extracted file
digest. Only input hashes and aggregate results are tracked. Do not
commit patent rows or intermediate observations.

Use the reaction column, preserving agents and unmapped atoms. Apply
the following exclusions in program order to 1,808,937 rows.

| First outcome | Rows |
|---|---:|
| No mapped C@H or C@@H marker | 1,503,789 |
| Exact duplicate string among marked rows | 111,125 |
| Over 1,200 characters, spaces or wrong separator count | 108,560 |
| Missing a marker on one side or multiple products | 10,553 |
| Outside the lexical scanner's syntax, across stages | 11,781 |
| Product composition in the reserved fifth | 14,428 |
| Over 100 reactant atoms or 80 product atoms | 359 |
| Incomplete, repeated, inconsistent or large maps | 2,075 |
| No comparable local site | 25,418 |
| Accepted for development | 20,849 |

The 9,480 product compositions use the [CCD partition function](../scripts/ccd.py).
Only the product defines the group. The [independent check](../scripts/grant_check.py)
found 9,563 records with some other fragment hashing to the reserved fifth.
That included 8,326 with such a reactant, 4,356 with a checked centre on
such a reactant and 1,981 with such an agent. These counts overlap.
This cannot serve as a participant-disjoint release challenge. A
composition match does not establish that a specific structure is shared.

## Independent prediction

Use the [tetrahedral SMILES convention](https://www.daylight.com/dayhtml/doc/theory/theory.smiles.html).
The selected carbon follows a previous atom. Its other two written
neighbours occur in lexical order. The virtual hydrogen after the
previous atom can be placed last by two swaps. Exclude atoms carrying
a ring digit, where the position of that digit can affect the order.
The [synthetic ring test](ring-methine.md) handles these cases separately.

For three single bonds to mapped heavy atoms and one H, use 1 for
clockwise `@@` and 2 for anticlockwise `@`. Invert on odd inversion
count when sorting the three neighbours into increasing map order.
All product atoms must be mapped. Require the same map-to-element
table on both sides and the same neighbouring map set at each target.
Prefer three distinct neighbour elements. For tied carbons require
distinct heavy bond-order sums, neutral atoms and matching hydrogen
counts. These tests distinguish ligands locally. Map order is a common
coordinate convention, never a CIP priority.

| Distinct neighbour elements on the less diverse side | Same in map order | Opposite |
|---:|---:|---:|
| 3 | 326 | 1 |
| 2 | 22,512 | 767 |
| 1 | 2,726 | 82 |
| Total | 25,564 | 850 |

RDKit 2025.09.3 parsed both roles without sanitization. Rotating the
smallest mapped neighbour to the first position is an even permutation.
Compare the final two to orient the chiral tag. Across 41,698 roles,
all 1,349,168 mapped element labels and 52,828 site assignments agreed.
A second automated review used F, O and N as ranked surrogate neighbours
and assigned CIP to the copied tag at 3,220 sampled positions. All
9,660 corresponding pin observations agreed. This provides a check on
the sign convention and no release authorization.

## Java observations and differences

[GrantStereo](../validation/differential/GrantStereo.java) receives only
row IDs and reaction strings. Use seed 19. Request CIP helpers, record
each mapped element, and for all three-connected carbons record the
index parity, implicit H count and neighbour maps in atom index order.
The [comparison](../scripts/grant_compare.py) converts the observation to
map order. Check each role after parsing with single-dot separation,
after mapped SMILES export and separated reparse, and after direct
default parsing. Report map discrepancies, missing tags, unexpected
neighbours, exceptions and reversals by stage. These checks do not
assert participant boundaries, agent transport, charges or ESR groups.

The pin and upstream results were byte identical. The [order audit](../scripts/grant_order.py)
examined all differences against the combined proposals. In 16,407
records the exported string led to a different index order on rereading.
There were 98,127 changed neighbour lists with parity zero, 87 with
unknown parity, 92 with an even permutation and a defined sign, and
723 with an odd permutation and the corresponding inverted sign.
All 99,029 changes preserve the tested local information. Neither
direct read changed. For each build and assertion setting all 158,484
target comparisons matched. Results are [recorded separately](../reports/grant-stereo.json)
from the [permutation check](../reports/grant-order.json).

## Reproduction

Use the [PubChem environments and three jars](pubchem.md), a fresh
local directory, and 7-Zip. Run from the repository root.

```sh
mkdir -p "$work"
7z x -so "$archive" >"$work/grants.tsv"
python3 scripts/test_grant_stereo.py
for split in data repeat
do
  python3 scripts/grant_stereo.py "$work/grants.tsv" "$work/$split"
done
python3 scripts/grant_capture.py "$work" "$work/out" "$pin" "$master" "$combined"
python3 scripts/grant_order.py "$work/out" >"$work/order.json"
cmp "$work/out/summary.json" reports/grant-stereo.json
cmp "$work/order.json" reports/grant-order.json
```

The collector binds the source, both preparations, the Java probe,
the comparison code, the grouping function and the libraries.
The first probe could append an empty role if an exception occurred.
The final version appends each pair only after it has been read.
No such exception occurred. All six captures were repeated.
