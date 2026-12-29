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
