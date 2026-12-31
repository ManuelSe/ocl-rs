# What changed at the 3HS4 zinc site?

The [first experiment](zinc-poses.md) showed that a small overall
RMSD could hide a displaced ligand nitrogen. The [follow-up](histidine-design.md)
kept both measures and inspected the coordinating histidines.
The [ordering defect](docking-nitrogen.md) can be established without
any assumption about this protein. The choice of a histidine tautomer
in a zinc site is a separate scientific question.

## Three preparations

* Detached extraction leaves three metal links and formal charge
  zero on Zn. His94 and His96 have −1 on NE2 at the start. On the
  parent their rings lose aromaticity and both nitrogens end up
  positive. With docking-019, NE2 stays at −1 and ND1 has +1.
  Both rings are aromatic. The coordination links remain.
* Isolated Zn(II) has no links. With docking-019 the two rings are
  aromatic with +1 at ND1 and a neutral NE2 with one hydrogen.
  The same assignment is seen on His119. In this preparation the
  coordinating sites can still carry hydrogens.
* For the sensitivity control, use isolated Zn(II) and make all
  three histidines neutral. Set the hydrogen-free acceptor to NE2
  on 94 and 96 and ND1 on 119. Place a hydrogen on the other nitrogen.
  The [probe](../validation/ensembles/ZincPreparation.java) does
  this explicitly. It makes no change to the proposed patch.

The [reader](../scripts/histidine_compare.py) identifies sites by
residue number and atom name in the PDB coordinates. It checks the
charges, explicit hydrogens and metal links in the recorded graph.
The starting assignment is held fixed between the isolated and
neutral cases. Outside the two nitrogens and CE1 of each ring and
their edited hydrogen attachments, atom records and the remaining
links must agree. Changing score, ligand or step count must leave
the prepared receptor unchanged.

## Pin and combined builds

The following counts use 144 settings. Each cell gives the number
of top poses meeting both criteria out of eight per scoring method.
The two coordinate frames duplicate the answers. Each represents
the same structure. The thresholds were RMSD at most 2 Å and Zn–N1
distance within 0.5 Å of 1.940 Å. The receptor and ligand were
prepared as in the first study.

| Build | Preparation | Top RMSD within 2 Å out of 16 | ChemPLP both | IdoScore both |
|---|---|---:|---:|---:|
| Pin | Detached | 14 | 0 | 8 |
| Pin | Isolated | 14 | 0 | 8 |
| Pin | Neutral | 14 | 2 | 4 |
| Combined dd248b9c | Detached | 16 | 0 | 8 |
| Combined dd248b9c | Isolated | 16 | 0 | 8 |
| Combined dd248b9c | Neutral | 16 | 0 | 8 |
| With docking-019, 35d83f74 | Detached | 16 | 0 | 6 |
| With docking-019, 35d83f74 | Isolated | 16 | 0 | 8 |
| With docking-019, 35d83f74 | Neutral | 16 | 0 | 8 |

The detached IdoScore change occurs with an anionic ligand and
zero perturbations in both frames. The first Zn–N1 distance moves
from 2.004 to 4.667 Å while RMSD stays below 2 Å. At twelve
perturbations the distance is 1.929 Å with the change. All sixteen
neutral-control comparisons between the combined trees gave
identical pose scores and distances. A charge correction can alter
a search result even if the small-molecule example passes.

## Isolated patch

A further [paired run](../scripts/histidine_pair.py) used the unchanged
4a80692d parent and only docking-019. This was chosen after seeing
the combined result. Both builds recovered the overall position
in all 48 conditions. Each preparation gave eight IdoScore and
zero ChemPLP hits on the joint criterion. The configuration with
the lost contact above went from 2.081 Å on the parent to 1.877 Å
with this patch alone. All sixteen neutral control results matched
between builds. The combined result therefore cannot be attributed
to the isolated patch alone. It is flagged in the local review.
The two builds agree on counts while individual scores and distances
change. No binding affinity comparison is implied.

## Verification and replay

Both rounds gave identical captures with assertions enabled and
disabled. Across both there are 240 conditions in 480 independent
JVMs. All 120 frame pairs gave identical pose measures and scores.
The first study's results on the pin and earlier combined tree were
also reproduced for both original preparations. See the [results](../reports/histidines.json).
The [independent audit](../scripts/histidine_audit.py) repeated
the mmCIF and RDKit calculation on all 1,920 poses, including
repeats. The largest absolute difference across the four distances
was below 8 × 10⁻¹⁵ Å. See the [audit report](../reports/histidine-audit.json).
[Nine negative controls](../scripts/test_histidine_compare.py)
changed ring membership, charge, hydrogen count, metal count,
imine order, CE1 charge, edge multiplicity, a hydrogen link and
a zinc link. All were rejected. A remote charge change was detected
in the receptor comparison and reversing the bond list was accepted.

Reuse the local files and comparison environment of the
[first study](zinc-poses.md). Here out contains the original raw
captures. Use new directories hist and pair. Use combined for the
earlier combined build, nitrogen for 35d83f74, parent for 4a80692d
and fixed for only docking-019 on that parent.

```bash
python scripts/histidine_capture.py "$archive" "$hist" "$gson" "$pin" "$nitrogen" "$combined" --workers 2
python scripts/histidine_pair.py "$archive" "$hist" "$pair" "$gson" "$parent" "$fixed"
python scripts/test_histidine_compare.py "$archive" "$hist"
python scripts/histidine_compare.py "$archive" "$hist" "$out" "$pair" | cmp - reports/histidines.json
python scripts/histidine_audit.py "$archive" "$hist" "$pair" reports/histidines.json | cmp - reports/histidine-audit.json
```
