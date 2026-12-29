# Two mapped stereocentres in a ring

On a symmetric ring the two assignments R,S and S,R can describe the
same meso molecule. A reaction can still require a particular assignment
at each map number. Comparing IDCodes alone would miss the exchange.
The [cyclic panel](../scripts/cyclic_rxn.py) checks both levels of
identity, extending the [mixed stereo panel](mixed-rxn.md) to saturated
five- and six-membered rings.

## Independent expectations

Use only the [development projection](ccd.md). Both input digests are
checked against [the CCD manifest](../reports/ccd.json). Each selected
record has single bonds, neutral atoms of natural isotopic composition,
one simple ring and two carbon stereocentres in that ring. All source
hydrogens are present. A row below names the two centres and their four
neighbours in descending priority, using one-based CCD projection rows.

| CCD | First centre | First ligands | Second centre | Second ligands | Source | Exchange symmetry |
|---|---:|---|---:|---|---|---|
| 17Y | 2 | 1, 6, 3, 9 | 6 | 7, 2, 5, 16 | S,R | yes |
| 3ZQ | 2 | 8, 3, 1, 11 | 3 | 7, 2, 4, 12 | S,S | yes |
| 40O | 2 | 8, 3, 1, 11 | 3 | 7, 2, 4, 12 | R,R | yes |
| 4DX | 2 | 7, 3, 1, 12 | 7 | 8, 2, 6, 21 | S,S | no |
| 6VV | 2 | 1, 6, 3, 9 | 6 | 7, 2, 5, 16 | R,R | yes |
| A1KDR | 1 | 7, 6, 2, 9 | 6 | 8, 1, 5, 18 | R,R | no |
| DNH | 3 | 7, 4, 5, 13 | 4 | 8, 3, 6, 14 | R,R | yes |
| IJ8 | 1 | 5, 4, 2, 8 | 4 | 7, 1, 3, 13 | R,S | yes |
| KFW | 3 | 1, 7, 2, 13 | 7 | 9, 3, 6, 20 | S,R | no |
| PA3 | 2 | 3, 1, 4, 11 | 5 | 6, 7, 4, 15 | R,S | no |
| W2J | 1 | 7, 3, 2, 10 | 6 | 5, 9, 3, 19 | R,R | no |
| XIF | 3 | 4, 5, 2, 12 | 5 | 6, 3, 7, 14 | R,R | no |

Atomic number distinguishes the first shell. For a tie, sort the next
atoms by decreasing atomic number, excluding the centre. In 17Y the
carbon attached to O,C,H outranks the carbon attached to C,H,H.
This strict comparison resolves all 24 sites before any ring closure
or stereo-dependent priority rule is needed. The script checks every
listed neighbour, bond, valence and ranking. The sign of the
[determinant](../scripts/ccd_rxn.py) of the three higher-priority
ligand positions relative to H fixes the source hand, positive for S
and negative for R. In an independent check using integer thousandths
of an ångström, replacing H by the central carbon preserved all signs.
Minimum absolute determinants were 8.204 and 2.572 Å³ respectively,
rounded to three decimal places.

For molecular identity, peel off pendant branches to find the ring.
Encode each ring atom by its element, hand and sorted attached trees,
including H. Take the least sequence over every rotation and both
directions. These exhaust the isomorphisms of a simple cycle. The
attached trees have no stereocentres and the priority orders are fixed
by constitution, so this also fixes equivalence of the whole molecule.
Compare with the sequence after reversing both hands to detect meso
configurations. Map numbers play no part in this calculation.

The pairs 17Y and 6VV, and 3ZQ and 40O, each share a constitution.
This leaves four symmetric constitutions with three configurations each
and six asymmetric ones with four each. Require a one-to-one relation
between these 36 classes and OCL IDCodes across all paths, map schemes,
orders and participants. Four classes are meso. Their Java chirality must
indicate a single meso isomer. All others must indicate a known enantiomer.

A separate check of the expected file used direct graph isomorphism.
Take the reactant from each record with the final six flags zero
(product unchanged from its CCD assignment, original maps, original
reactant order, no reflection and V2000). This leaves 12 × 4 labelled
assignments. Enumerate one-to-one heavy atom matches preserving element,
H count, charge, isotope and hand. Require adjacency and non-adjacency
to each previously matched atom to agree. All 2,304 ordered pair
decisions matched equality of the calculated class numbers. Repeating
with both labels inverted on one side confirmed all 48 meso decisions.
These extra checks concern the independent expectations only.

## Reaction records and controls

RDKit reads the 3D molfile for each selected record. Its warning about
a 2D header is expected. Both the stored coordinates and RDKit's resulting
3D flag are checked. Remove the H vertices for drawing. Independently
invert either, both or neither centre on each side. Cross those 16
transitions with V2000 or V3000, reversed order on either the left or
right, reflected or original layout, and two sparse map schemes. Row
i maps to 1 + 41(i − 1) or its complement under n → 1000 − n.
The synthetic records test interchange without assuming that any of
the transformations can be performed chemically.

The [Java probe](../validation/differential/CyclicRxn.java) requests
CIP helpers on each participant. It captures the original before and
after export, reads both exported tables while ignoring their embedded
reaction codes, reads both with the default parser and decodes both
comments directly. Require the two source snapshots to match. RDKit
reads the input and both exports. Adjust each tetrahedral tag by the
permutation from its neighbour order to the listed priority order,
with implicit H last. On an independent copy with maps and cached
CIP labels removed, require RDKit's CIP labeler to agree. All paths
check mapped elements, charge, isotope, H counts, bonds, planar layout,
absolute stereo and both site assignments.

| Per build and run | Result |
|---|---:|
| Distinct RXN records | 3,072 |
| Unchanged, first only, second only, both changed | 768 each |
| Java reaction checks across eight paths | 24,576 passed |
| RDKit reads across three paths | 9,216 passed |
| False retention hypotheses rejected one site at a time | 33,792 |
| Valid reaction substitutions rejected | 864 |
| Further capture and comparison controls rejected | 26 |

For the substitutions hold the reactant fixed and substitute each of
three altered products for the unchanged one. Use all four starting
assignments, both input formats and all three RDKit reads at fixed
ordering, maps and layout. All 864 alternatives parse. In 72 of them
the wrong product has the same unmapped identity as the expected one.
Checking the two mapped centres rejects even these cases. The remaining
controls exercise the individual Java paths, a meso exchange, a duplicate
map, H count, coordinates, bonds, ESR, molecular chirality and split or
merged identity classes.

## Replay

Use Python 3.12.3, RDKit 2025.09.3, JDK 21 and Gson 2.11.0.
Supply new output directories for both runs.

```sh
for run in first second
do
  python scripts/cyclic_rxn.py "$CCD_DEVELOPMENT" "$OUT/$run" "$GSON" "$PIN" \
    --candidate union="$COMBINED"
done
diff -rq "$OUT/first" "$OUT/second"
```

The input, independent expectations and Java observations are kept
separate. Two runs on 8b796f0e and the combined tree d84ca23b produced
matching captures.

| File | SHA-256 |
|---|---|
| input.jsonl | `a71b85ef13991c8d01cd6c663138d88c90ba28ed7b90534af036ec634db1fc5c` |
| expected.jsonl | `f858471bc22acfb43d3a570f638d1bc5b76ae4cb493d1e61e647a61623aac4b0` |
| pin.jsonl and union.jsonl | `cf88e320f96ad6e5c547f3ace3e5663a3eb3e8bc28c9f2a9a359ad3403d9c9bc` |

This standalone panel adds no fast-suite counts. Fused systems,
relative or unknown stereo, restricted amine inversion, isotope-dependent
ranking and 3D RXN export remain outside its scope.
