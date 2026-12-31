# Nitrogen charge during docking preparation

The numbering effect in docking-019 is reproducible without a metal
or protein. [The test](../validation/java/src/test/java/DockingNitrogenTest.java)
changes only the indices of two nitrogens in `[n-]1cncc1`. The graph,
bond orders, charges and proton locations travel with the atoms.
The output charge changes from +1 to +2 after swapping 0 and 2.
Both assignments destroy the aromatic ring. Ring, CIP and All helper
levels give the same discrepancy. This is a numbering defect even
without a prediction of the most likely charge in solution.

## Cause and controls

The basicity check accepts negatively charged nitrogen. A direct
assignment of +1 to an atom of charge −1 adds two protons at once
when implicit hydrogens are assembled. A nitrogen processed earlier
can also have been protonated. An azide in `CN=[N+]=[N-]` acquires
two H and net charge +2. The strict charge correction in merged
[PR 228](https://github.com/Actelion/openchemlib/pull/228) is in a
different caller. That method balances an outstanding charge.
DockingUtils has no such target.

In the draft an ordinary unpaired −1 nitrogen is neutralized first.
Ring helpers are refreshed. Only neutral nitrogen is then considered
for the normal basicity rule. The unbalanced-charge check excludes
both terminal sites in azide. Metal coordination bonds, radicals and
explicit valences exclude an anion from the first pass. Adding one
to all nitrogen charges would protonate methyl azide and leave a
deprotonated amine short of the result for its neutral form.

## Independent checks

[Sixteen cases](../validation/differential/NitrogenPanel.java)
use three helper levels and twelve presentations including the
original numbering, one exchange and ten seeded shuffles. These
presentations can repeat. For each call check total charge, number
of N-bound hydrogens and aromatic atom count. Check the result
again after another call. Retain all heavy atom maps and associated
elements, mass labels, radical and valence settings.

| Case indices | Input | Charge | N-bound H | Aromatic atoms |
|---|---|---:|---:|---:|
| 0–1 | Imidazolate and imidazole | +1 | 2 | 5 |
| 2–3 | Pyrrolide and pyrrole | 0 | 1 | 5 |
| 4–5 | Dimethylamide anion and dimethylamine | +1 | 2 | 0 |
| 6–7 | Deprotonated and neutral acetamide | 0 | 2 | 0 |
| 8 | Methyl azide | 0 | 0 | 0 |
| 9 | Azide ion | −1 | 0 | 0 |
| 10–11 | Deprotonated and neutral methanesulfonamide | 0 | 2 | 0 |
| 12 | Nitrogen anion coordinated to Zn(II) | +1 | 0 | 0 |
| 13–14 | Explicit valence or radical anion | −1 | 0 | 0 |
| 15 | Glycine | 0 | 3 | 0 |

The paired predictions use ordinary valence and OCL's existing
basicity choices for the neutral forms. Those choices are model
assumptions. No pH or experimental affinity is inferred. In particular,
unpaired anions such as deprotonated sulfonamides can still gain a
proton. This helper is inappropriate when a curated protonation
state must be retained. The initially neutral metal-bound nitrogen
policy remains unchanged.

The [panel](../reports/nitrogen-panel.json) gives 324 failed
presentations out of 576 on the pin, parent, master and previous
combined tree dd248b9c. Of the 36 imidazolate presentations, 27
produce +1 and nine produce +2. All 576 pass on the isolated draft
8c7cd7cab and combined tree 35d83f74. Both assertion modes agree.
The uncorrected builds emit different counts of null-vector
warnings. Only that exact diagnostic is counted separately.
No coordinates are validated by this panel.

All 92 adjacent tests have identical outcomes before and after
the patch in each assertion mode on the pin, parent and combined tree.
Two earlier IdoScore failures on the draft parent occur at different
lines with assertions disabled. This difference remains unchanged.
One run lost its test classes during Maven cleanup. It was repeated
against a private copy of the compiled tests.

## Replay

Use Java 21 and a Bash associative array `builds` mapping each
name below to its local JAR. Use a fresh directory as `work`.
Names current26 and master denote 4a80692d and 46b34fc3 respectively.

```bash
javac -proc:none -cp "$pin" -d "$work" validation/differential/NitrogenPanel.java
for build in pin current26 master docking-019 union78 union79
do
  for flag in ea da
  do
    java -"$flag" -cp "$work:${builds[$build]}" NitrogenPanel >"$work/$build-$flag.panel"
  done
done
python3 scripts/nitrogen_panel.py "$work" | cmp - reports/nitrogen-panel.json
```
