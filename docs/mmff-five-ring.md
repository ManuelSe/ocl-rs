# MMFF charge conservation in fused rings

## Diagnosis and scope

A ten-carbon perimeter with alternating bonds and a single chord
between atoms 3 and 9 defines the fused five- and seven-membered
rings of azulene. Replacing non-junction CH by neutral N retains one
double bond at each position. All formal charges remain zero.
For `C1=NN=C2C=CC=CC=C12`, two nitrogens are instead assigned
type 76 by MMFF. Each receives a charge of −0.5. The example prints
−1 on 8b796f0e, 2026.12.2 and 4a80692d, and zero on proposal
299b1f30 and its integration with the other 471 changes.

The five-membered ring test permits one atom with no double bond.
When all five have a double bond the allowance goes unused, yet
the ring passes. A neutral divalent N can consequently reach the
N5M anion branch. A second problem remains after requiring one
lone-pair contributor. `MMFFMolecule.ringIsMMFFAromatic` documents
five- and six-membered rings. Seven-membered rings can pass by
falling through to true. `Bond.getType` then treats even the
non-junction conjugated single bonds as aromatic for bond typing.
The general OCL ring flags remain unchanged throughout.

## Checks

[MmffFiveRingTest](../validation/java/src/test/java/MmffFiveRingTest.java)
crosses all 256 choices of nitrogen substitution at the eight
non-junction sites with two phases of the alternating perimeter.
On the pin, both charge sums are −1 when at least one of the three
five-ring sites is nitrogen, giving 448 failures of neutrality.
Both sums are zero throughout with the two changes. In all-carbon
azulene the tested single bond in the seven-ring changes from type
0 to 1. The pyrazolide anion retains two half charges. Neutral
pyrazole, furan, thiophene and indole retain their five-ring
assignment. Deliberately requiring bond type 0 on the correction
or no half charges in pyrazolide failed the intended assertions.

With [the CCD driver](../scripts/ccd_mmff.py), use the comparison
environment in [the CCD notes](ccd-mmff.md). Supply a fresh output
directory for every run. These examples run on a given JAR.

```bash
python3 scripts/ccd_mmff.py --fused "$JAR" "$OUT/default"
python3 scripts/ccd_mmff.py --fused --keep-bonds "$JAR" "$OUT/localized"
```

The default RDKit 2025.09.3 comparison sanitizes the graph before
MMFF94 typing. The second comparison skips aromaticity assignment and
Kekulization during that preparation, checks every bond order and
charge, and still runs RDKit's MMFF aromaticity model. See the
[RDKit model source](https://github.com/rdkit/rdkit/blob/Release_2025_09_3/Code/GraphMol/Aromaticity.cpp#L861-L1032).
The observations from Java must be identical for these comparisons.
A nonzero exit is required if any residual remains.

| Build and comparison | Type differences | Partial charge differences | Wrong total |
| --- | ---: | ---: | ---: |
| Pin, release and parent, either | 512 | 512 | 448 |
| Five-ring change alone, default | 245 | 483 | 0 |
| Five-ring change alone, localized | 0 | 456 | 0 |
| Joint proposal and integration, default | 245 | 254 | 0 |
| Joint proposal and integration, localized | 0 | 0 | 0 |

Counts are graphs among 512 with 7,168 atoms. Four atom and bond
orders were captured twice. The localized comparison isolates the
effect of matching the input representation. It does not resolve
the default comparison. See the [1,500 additional graphs](mmff-fusions.md)
for adjoining six-ring changes, including lost agreements under
alternative preprocessing.

The net-charge defect is reproducible. **S2-B** reflects the wider
parameter choices involved in its correction. The synthetic graphs
test assignment logic. No claim is made about their stability,
physical energies or the preferred Kekulé form.
