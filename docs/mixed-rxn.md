# Tetrahedral and alkene changes in one RXN participant

The [mixed panel](../scripts/mixed_rxn.py) combines the [tetrahedral
checks](rdkit-rxn.md) and [alkene checks](alkene-rxn.md) on a single
molecule on each side. In three of the six molecules the stereocenter
is directly attached to the alkene. A retained hand can accompany an
inverted alkene, and vice versa. Each combination is tested separately.

## Independent source assignments

Only public [CCD development structures](ccd.md) are used. Verify the
two development file hashes in [the manifest](../reports/ccd.json).
For each SDF atom compare element, charge, mass and 3D position to the
corresponding mmCIF row. RDKit warns for all six structures that the SDF
headers say 2D despite nonzero Z. Require 3D input before removing H
vertices. The synthetic reaction records describe file semantics and
make no assumptions about reaction feasibility.

The table uses one-based CCD rows. For each center order all four
ligands by chemical priority. Evaluate the [signed volume](../scripts/ccd_rxn.py)
in this order. For the alkene list the higher-priority ligand at the first
end, both alkene carbons, then the higher-priority ligand at the other end.
Use [projected directions](../scripts/alkene_rxn.py) both on the source 3D
coordinates and on the resulting 2D structures.

| CCD | Center | Ligands in priority order | Alkene path | Source |
| --- | ---: | --- | --- | --- |
| 39Y | 6 | 5, 8, 7, 14 | 2, 3, 4, 5 | S, E |
| A1EAJ | 3 | 7, 4, 2, 11 | 6, 1, 2, 3 | S, Z |
| AMB | 9 | 8, 5, 1, 18 | 9, 1, 2, 3 | S, Z |
| F7V | 2 | 1, 3, 5, 12 | 5, 6, 7, 8 | S, E |
| HNE | 4 | 10, 3, 5, 14 | 1, 2, 3, 4 | R, E |
| UZA | 2 | 1, 3, 12, 5 | 7, 8, 9, 10 | S, E |

In the amino acids N ranks first and carboxyl C outranks the other C
neighbors by its oxygen attachments. UZA has four heavy ligands and its
methylene outranks methyl. For HNE, hydroxyl O ranks first and the
alkenyl C outranks the adjacent methylene. In 39Y, both methylenes outrank
methyl. Their next carbons distinguish the alkenyl side from the ethyl end.
A1EAJ has two C substituents at alkene carbon 2. Carbon 3 has a nitrogen
neighbor and outranks methyl. All other alkene ends have one heavy
substituent and one hydrogen.

## Panel and checks

Choose either hand and either alkene configuration independently on
each side. Cross the 16 transitions with V2000 or V3000, reversal of
atom order on either side, reflection of the drawing and both mapping
schemes. Heavy row i has map 1 + 41(i − 1) or its complement under
n → 1000 − n. RDKit draws each isomer in 2D and writes the RXN block.
There are 1,536 distinct records, 768 per format. Exactly 384 retain both
assignments, 384 change only the hand, 384 change only the alkene and
384 change both.

Two fresh JVMs run [CcdRxn](../validation/differential/CcdRxn.java)
and [AlkeneRxn](../validation/differential/AlkeneRxn.java) respectively.
Require agreement on record IDs, atom rows including coordinates, and
both directions of every edge before combining the observed atom and
bond CIP labels. Both probes request CIP helpers. Check mapped
connectivity, element, charge, mass, valence-derived hydrogen counts,
absolute groups and both configurations against the reference. The
default parser may use the embedded reaction code. Force table reads
separately to expose errors that would be hidden by the comment.

For RDKit readback, adjust the tetrahedral neighbor order by its
permutation parity and the alkene tag by its actual defining atoms.
Clear maps and cached CIP labels on a copy. Require RDKit's CIP labeler
to reproduce both adjusted assignments. This cross-check does not
supply the source expectations.

## Results

| Checks per build and run | Reactions passed |
| --- | ---: |
| OCL source before and after export | 3,072 / 3,072 |
| OCL forced tables in both versions | 3,072 / 3,072 |
| OCL default parse in both versions | 3,072 / 3,072 |
| OCL direct decoding of each comment | 3,072 / 3,072 |
| RDKit input and both exported versions | 4,608 / 4,608 |

On each of the 11 paths, false retention of the hand was rejected 768
times and false retention of alkene configuration 768 times. For a
change to both sites, test the two false hypotheses separately.
On the first pin capture, inverting one product assignment on one Java
path failed only that path in all 16 controls. Five further controls
covered relative stereo, explicit H, map, H count and bond order.
Six capture checks rejected a missing, extra or wrongly identified row
in either stream.

For 72 further controls, start with each unchanged source molecule in
both RXN versions. Substitute a real input or either Java export for a
product with only its tetrahedral or only its alkene assignment inverted.
The RDKit read succeeded in all cases. The comparator rejected every
substitution for the affected site.

## Reproduction

Use JDK 21, Gson 2.11.0, Python 3.12.3 and RDKit 2025.09.3. Supply fresh
output directories. All generated records stay local.

```sh
for run in first second
do
  python scripts/mixed_rxn.py "$CCD_DEVELOPMENT" "$OUT/$run" "$GSON" "$PIN" \
    --candidate comparison="$COMPARISON" --candidate union="$COMBINED"
done
diff -rq "$OUT/first" "$OUT/second"
```

The pin 8b796f0e, comparison 4a80692d and combined tree d84ca23b produced
identical observations. Two fresh runs reproduced these hashes.

| Artifact | SHA-256 |
| --- | --- |
| Inputs | `2940adb2000c711df6055e2570c09e1603fecac69a9cc562ed01cb55eeb29091` |
| Atom capture | `b76df145683a4311946c489d770a77bdf369a814c9b2a139e0e4f7a14b58347c` |
| Bond capture and RXN exports | `9ccef8f93e103ee2a407b9be8e2b7e304b3cc985da255d5d1378fe64a540a289` |

This standalone comparison adds no fast-suite or instrumented coverage.
Only assigned absolute tetrahedral and alkene stereo in neutral acyclic
components is covered. Unknown configurations, constrained rings and
multiple interacting stereocenters are still outside this panel.
