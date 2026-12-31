# Sensitivity to local protonation at the 3HS4 zinc site

This follow-up was chosen after the [first study](azm-design.md)
showed a pose within 2 Å RMSD but with N1 more than 4 Å from zinc.
It is exploratory. It cannot establish a preferred protonation model.

Reuse the first study's bound inputs, two coordinate frames and
four poses per run. Use the pin and both combined trees immediately
before and after docking-019. Compare detached assembly, disconnected
Zn(II) and disconnected Zn(II) with three neutral histidine rings.
The last variant is an explicit sensitivity control. Require the
three native coordinating nitrogen positions to have zero hydrogens
and supply one at the other nitrogen of each ring. Check both
nitrogens in each ring before and after the change, and check
the full receptor for changes at unrelated sites.

Use the same SMILES, parser seed, search settings, scores, distance
metrics and assignment checks. Both scores, two ligand charges and
zero and twelve steps are required. Reuse the four identical replays
of the original detached and disconnected settings when available.
Use both assertion modes for additional captures. Check that the
protein preparation does not depend on the query or score. Report
failures and retain the original observations. Do not pool the
results into the first study.
