# Changes between successive conformers

## Development plan

Use the two existing [three-rotor captures](three-rotors.md). This is
a follow-up analysis of data already examined for slot frequencies.
It provides no held-out evidence. Define this screen before inspecting
the transition counts. Keep 12,288 paired seeds, two strategies and
both traversals. Read the six-atom path from methyl to chlorine.
Require agreement between the projected angles on the first capture
and oriented plane normals on the second for every recorded state.

For each consecutive pair of the 28 slots, record which of the three
signed torsion sectors changed. Bit weights 4, 2 and 1 run from the
methyl end. Zero means that none changed. The first transition to
an exhausted slot has category 8 and all later transitions have
category 9. A pose after exhaustion is invalid. Do not remove short
streams or condition on returning the next structure.

For each of 2 × 27 × 10 cells compare the fraction of forward and
reverse traversals in that category. Use one paired indicator difference
per seed, bounded by −1 and 1. Simultaneous two-sided 99% Hoeffding
intervals have radius sqrt(2 ln(2 × 540 / 0.01) / 12288). Require
every interval strictly inside ±0.09, the margin for traversal effects
in the original [paired screen](powered.md). The union bound on failing
at least one cell at zero effect is 1080 exp(−12288 (0.09 − radius)² / 2).
Require power above 99% at zero. No independence is assumed between
slots, rotors or strategies. As in the previous study, inference assumes
independent seed blocks. The family applies to this development screen
alone. These movements are between generated structures and do not
represent physical time evolution.

## Results

The [development report](../reports/rotor-transitions.json) covers
49,152 paths and 1,327,104 consecutive pairs. All 1,376,256 slots
matched between the two angle calculations. The radius was 0.04343242
and the lower bound on power at zero was 0.99823356. All 540 intervals
were inside the development margin.

| Largest absolute effect in each strategy | From slot → to slot | Changed rotors | Forward | Reverse | Forward minus reverse |
| --- | --- | --- | ---: | ---: | ---: |
| Pure random | 19 → 20 | Middle and chlorine end | 1,845 | 1,639 | +0.016764 |
| Adaptive random | 16 → 17 | Methyl end only | 620 | 903 | −0.023031 |

The mask describes which sectors changed. It does not encode the
direction of a change, its angular size or motion within a sector.
The development result cannot establish equality of individual paths,
rare events or distributions in other molecules.

## Reproduction

Use the local captures from the three-rotor study. Their combined size
is about 843 MiB. Both must match the recorded digest. The screen
writes a local report and does not replace the checked-in report.

```sh
python3 scripts/rotor_transitions.py
python3 scripts/test_rotor_transitions.py
```

Three analyses agreed on every result. Only source fingerprints changed
during formatting and the move to pairwise iteration. The six tests
check all 729 ordered pairs of live states and reconcile the first and
later exhausted counts against both previous slot marginals. Controls
reject missing, reordered or inconsistent data. A synthetic pair of
streams preserves every individual slot frequency but changes the
transitions from constant to switching. The four affected cells are
rejected, two in each strategy. No independent review is implied.
