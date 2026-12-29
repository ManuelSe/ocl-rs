# Spiro junctions in mapped RXN records

The [cyclic panel](cyclic-rxn.md) covers two stereocentres on one simple
ring. The [spiro study](../scripts/spiro_rxn.py) instead asks whether
the atom shared by two rings is stereogenic. It checks two enantiomer
pairs with four distinct paths from the junction. In a third pair the
stereocentre lies elsewhere, and the junction has two equivalent arms.
The map numbers distinguish those arms for tracking. They must have
no effect on chemical priority.

## Independent source assignments

Use six records from the [CCD development split](ccd.md). Each member
of a pair has its own 3D record. No inversion of an input chiral tag is
needed. The script checks the projection digests, atom rows, coordinates,
neutral valences and agreement of the mapped graphs within each pair.
The two simple rings have only the junction in common. Connectivity
and two independent cycles are checked explicitly.

Positions below use one-based rows of each original CCD record. For
ligands a, b, c, d in priority order, compute the determinant of
a − d, b − d, c − d. Positive denotes S and negative R. These values
also agreed with direct integer arithmetic in thousandths of an ångström.

| CCD | Ring sizes | Junction | Centre | Priority order | Determinant (Å³) | Hand |
|---|---|---:|---:|---|---:|---|
| A1AP9 | 5, 6 | 9 | 9 | 11, 8, 4, 10 | 10.508 | S |
| ZV5 | 5, 6 | 11 | 11 | 2, 9, 6, 3 | −10.517 | R |
| A1BFR | 6, 5 | 5 | 5 | 12, 4, 7, 6 | 10.694 | S |
| NZ7 | 6, 5 | 5 | 5 | 12, 4, 7, 6 | −10.702 | R |
| A1KTO | 6, 4 | 5 | 1 | 10, 2, 4, 12 | 8.233 | S |
| A1KPM | 6, 4 | 5 | 1 | 10, 2, 4, 12 | −8.221 | R |

For A1AP9 and ZV5, nitrogen outranks carbon. Among the three carbons,
the carbonyl has the next shell O,O,N, followed by N,H,H then C,H,H
for the methylenes. ZV5 has a different atom order. Its rows in A1AP9
heavy-atom order are 12, 4, 5, 6, 1, 8, 7, 9, 11, 3, 2, 10.

For A1BFR and NZ7, N12 ranks first and C6 with C,H,H ranks last.
C4 and C7 each begin with O,H,H. The unbranched paths C4–O14–C3–C2–N12
and C7–O15–C11–C6–C5 first differ at the last step. Nitrogen outranks
the ring closure duplicate of the junction carbon. The script checks
the single bonds and the terminating elements along these two paths.

In A1KTO and A1KPM, C6 and C7 are both methylenes between C5 and N9.
Interchanging them preserves the graph. C5 must therefore have no
assignment. At C1, O10 ranks first. C2 has N,H,H which outranks C4
with C,H,H. The explicit H at row 12 ranks last.

## Checks

Choose either member of a pair on each side. Map heavy role i to
1 + 41(i − 1) or its complement under n → 1000 − n. Place the four
junction neighbours first in all 24 orders on the reactant and use
the reverse order on the product. Verify the map sequence by reading
the generated tables. Reflect or retain the 2D drawing before writing
V2000 or V3000. The full cross gives 2,304 distinct reaction records,
half retaining configuration. These records test file interchange and
carry no reaction feasibility claim.

The [Java probe](../validation/differential/CyclicRxn.java) requests
CIP helpers and captures eight paths. Check the original before and
after export, both forced tables, both default reads and both embedded
reaction codes decoded directly. Each side must report a single absolute
stereocentre at the expected map with the assigned hand, and a known
enantiomer. Require a one-to-one relationship between the six independent
classes and observed IDCodes across both roles and all paths.

Read the input and both exports in RDKit. Correct each tetrahedral
tag for the permutation of its actual neighbours relative to the listed
priority order. Require agreement with a second assignment after
removing maps and cached labels on a copy. Compare elements, H counts,
isotopes, charges, mapped edges, planar layout and site assignments on
all paths. The expected labels come from the source geometry.

| Result on each build per run | Count |
|---|---:|
| Java reaction checks passed | 18,432 |
| RDKit reads passed | 6,912 |
| False retention hypotheses rejected | 12,672 |
| False inversion hypotheses rejected | 12,672 |
| Damaged captures rejected | 43 |

The additional controls change one product hand on each of eight Java
paths for each scaffold. Six further controls per scaffold damage maps,
H count, isotope, bond order, stereo type or molecular chirality.
One control adds a spurious assignment at the symmetric spiro junction.

## Replay

Run with Python 3.12.3, RDKit 2025.09.3, JDK 21 and Gson 2.11.0.
The source molfile header warning in RDKit is expected. The script
checks the 3D flag after reading the nonzero Z coordinates. Use fresh
output directories and keep the independent expectations separate
from each build's observations.

```sh
for run in first second
do
  python scripts/spiro_rxn.py "$CCD_DEVELOPMENT" "$OUT/$run" "$GSON" "$PIN" \
    --candidate union="$COMBINED"
done
diff -rq "$OUT/first" "$OUT/second"
```

The pin 8b796f0e and combined tree d84ca23b gave identical observations
in two runs.

| Artifact | SHA-256 |
|---|---|
| input.jsonl | `656158edf5ce0470fec918df54b4f945ce794dc34e9b63794b3f116c0a7711ed` |
| expected.jsonl | `a3b267deb753799cf33bd603161d60b27a85ad7120f5f200f9c67eaeec83a02e` |
| pin.jsonl and union.jsonl | `6075360ab134fc25b596cf9b36d81c14b9f33adfb4a48d648072fea37e125b41` |

This standalone study adds no integrated test counts. It does not
cover pseudoasymmetric spiro centres, unresolved stereo, charged
participants or ranking through arbitrary polycyclic networks.

A further replay on combined tree 55c78c9b matched all four digests
above. The comparison used only the development projection.
