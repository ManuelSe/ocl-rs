# Mapped alkene configurations in external RXN records

The [2D amino acid panel](rdkit-rxn.md) checks tetrahedral centers. This
companion checks double bonds and includes a conjugated pair in which
only one double bond changes. The six public structures come from the
[CCD development files](ccd.md). RDKit wrote the reaction records.
The pairing, direction, mapping and combination of participants are
synthetic. They test file semantics without inferring reaction feasibility
or a unique correspondence of atoms. No reserved data were used.

## Independent configurations

The [driver](../scripts/alkene_rxn.py) verifies both development hashes
against [the CCD report](../reports/ccd.json). It compares the element and
ideal position of every SDF atom to the mmCIF-derived record at the same
index. RDKit warns for all six SDF blocks that a 2D header accompanies
nonzero Z coordinates. Each imported conformer must actually be 3D.
The expected configurations are calculated from the mmCIF coordinates.

| Components | Higher priority, alkene C, alkene C, higher priority | Expected configurations |
| --- | --- | --- |
| 9A4, 9A7 | 2, 3, 4, 5 | Z, E |
| A1KD0, A1IRB | 4, 5, 6, 7 | Z, E |
| 2VS, 6OH | 1, 3, 4, 5 | E, E |
| 2VS, 6OH | 4, 5, 6, 7 | Z, E |

Numbers are one-based CCD atom rows. At each CH terminus carbon
outranks H. At C6 of 2VS and 6OH the hydroxyl O outranks the carboxyl C.
Project the two higher-priority substituent vectors perpendicular to the
alkene axis. Opposite projections give E and aligned projections give Z.
Reject zero lengths and absolute cosine at or below 0.95. All eight
original sites exceeded 0.99. The same sign test on the 2D drawing checks
the geometry independently of its assigned label. Twelve simple examples
exercise three axis directions, both configurations and reversed traversal.

Heavy atoms use sparse maps starting at 1, 301 and 601 in the three
families respectively, increasing by 13 per atom. Rows 8 and 14 are
exchanged for A1KD0 to match the carbonyl and hydroxyl oxygens in A1IRB.
Complementing every map under n → 1000 − n changes the map order and
exercises map 999. All sides must preserve the mapped atoms, individual
participant boundaries, charge, mass, hydrogen counts and bond orders.
Hydrogens are explicit vertices in the source reference and implicit in
the reaction drawings. The reference checks valences 1, 4 and 2 for H,
C and O respectively. The isomers in each pair have identical mapped
graphs.

## Reading and writing

Select any two families, then choose either isomer independently for
both participants on each side. Combine those 48 choices with both RXN
versions, reversal of the participant and atom order on either side,
both map schemes and reflection of the layout. All 768 input records are distinct, with
384 per version and empty comment lines. Reflection preserves E/Z.
Across both sides, 4,096 alkene assignments are checked per path,
2,560 E and 1,536 Z.

The [Java observer](../validation/differential/AlkeneRxn.java) requests
CIP helpers, then records the mapped drawing and bond CIP assignments.
The independent RDKit reader compares the relative positions of the
actual stereo-defining atoms. Choosing the other substituent on one
terminus reverses the interpreted tag. This avoids treating atom map
numbers as chemical priorities.

| Paths per build | Reactions passed per run |
| --- | ---: |
| RDKit input and both OCL outputs read by RDKit | 2,304 / 2,304 |
| OCL input before and after both writes | 1,536 / 1,536 |
| Rewritten V2000 and V3000 tables read with the comment ignored | 1,536 / 1,536 |
| Both rewritten files read with the default OCL reader | 1,536 / 1,536 |
| Both embedded comments decoded directly without requesting coordinates | 1,536 / 1,536 |

There are 192 retention cases, 384 reactions with one changed participant
and 192 with both changed. The incorrect
retention hypothesis was rejected on stereo grounds for every changed
product on all 11 paths. Each external format and the pinned Java source
observation rejected eight separate product mutations covering H count,
duplicate map, missing participant, bond order, missing and inverted
labels, inverted geometry and collapsed geometry. In eight further
controls, inverting just one observed product assignment on a single
Java path failed only that path. Both missing RXN exports and three
record defects covering omission, duplication and wrong identity were
also rejected.

## Reproduction and limits

Use Java 21, Gson 2.11.0, Python 3.12.3 and RDKit 2025.09.3. Supply
the checked development folder, pinned JAR and desired comparison JARs.
Use fresh output directories. Generated records and captures stay local.

```sh
for run in first second
do
  python scripts/alkene_rxn.py "$CCD_DEVELOPMENT" "$OUT/$run" "$GSON" "$PIN" \
    --candidate comparison="$COMPARISON" --candidate union="$COMBINED"
done
diff -rq "$OUT/first" "$OUT/second"
```

Pin 8b796f0e, comparison 4a80692d and combined tree aa9204f6 produced
byte-identical captures in two fresh runs. No differences were found.

| Artifact | SHA-256 |
| --- | --- |
| Generated inputs | `5d6d9cd90cd30b1e177a9e04d1d2ca3ab9d5ef487daafc6962a0a0bc43e50dce` |
| Each Java capture including exported files | `a285e16ed88f3fbd278f5533b281ca880a79847365c50de3c461ca6abba6031f` |

This is a standalone development comparison. It adds no fast-suite,
mutation-agent or instrumented coverage counts. The scope is neutral,
acyclic components with assigned configurations. Unknown configurations,
ring constraints, isotopes and mixed stereo classes in the same external
record remain outside this panel.
