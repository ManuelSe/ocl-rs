# Acetazolamide redocking in 3HS4

In 92 of 96 conditions the top pose fell within 2 Å of the native
ligand. Only 48 also placed N1 within 0.5 Å of its original distance
to zinc. All 96 contained a pose within 2 Å somewhere in the first
four. A lower-ranked pose was closer in 52 conditions.

| Score | Searches | Top within 2 Å | Top meets both | Median top RMSD | Top Zn–N1 range |
|---|---:|---:|---:|---:|---:|
| ChemPLP | 48 | 44 | 0 | 1.454 Å | 3.147–5.149 Å |
| IdoScore | 48 | 48 | 48 | 1.068 Å | 1.947–2.081 Å |

These counts describe one complex. The two frames and the receptor
variants often give the same answer. No inference about relative
performance on other structures or binding affinity follows.
The [protocol](azm-design.md) specifies both distances. The native
ligand defines the site, the initial orientation and the reference
for scoring recovery. The native Zn–N1 distance is 1.9402 Å.

## Assembly and search

[3HS4](https://www.rcsb.org/structure/3HS4) includes three
[AZM](https://www.rcsb.org/ligand/AZM) copies. Select A 701 by
its link to A 301 zinc. The nearest RMSD to either other copy over
all poses was above 18 Å. The reference uses CCD bonds and archive
coordinates. The query is parsed separately with seed 19. Neutral
and N1 anionic forms are distinct input assumptions. DockingEngine
uses its own ligand-pose seed, four requested starts and four
results, an 8 Å site parameter, no MCS constraint and zero or twelve
perturbations after initial optimization.

The pin, master 46b34fc3 and combined tree dd248b9c were compared.
The [capture](../validation/ensembles/ZincPose.java) uses detached
extraction without assignment of nearby waters. One zinc was
retained at the native position with formal charge zero and three
zero-order links. No water, glycerol or AZM coordinates were
retained in the receptor. The second preparation explicitly removes
all such nonprotein sites and inserts a disconnected Zn(II). Each
prepared receptor has 4,071 atoms on the pin or 4,068 on the other
two builds. After the search the receptor, reference and query
graphs and coordinates were unchanged.

Within each condition both fresh processes per assertion mode
and the two assertion modes produced identical captures. No searches
failed. The [comparison](../scripts/zinc_compare.py) counts just one
of the four copies. All 48 pairs of prepared receptor variants have
identical per-pose scores, contributions and distances, as do the 48
PDB and mmCIF pairs after accounting for the coordinate convention.
The engine prealigns the system using the native ligand. The PDB
reader changes the sign of y and z. The two frames are related by
a proper rotation.

In 188 of 192 ChemPLP poses the METAL contribution was zero. The
other four are repetitions across the two frames and preparations
of the top anionic pose on the combined tree with twelve steps.
Its METAL value is −6 but the N1 distance is 4.530 Å. That score
alone cannot identify the coordinating atom. The [shell control](zinc-shell.md)
tests the geometry with three known acceptors. Actual receptor
protonation is a separate question.

## Validation and replay

The [results](../reports/zinc-poses.json) include every ranked score
and both distances. An element, charge, hydrogen and bond order
comparison leaves two assignments differing only in O1 and O2.
RMSD uses the receptor frame without superposition. A separate
[calculation](../scripts/zinc_audit.py) starts from mmCIF via Gemmi
0.7.3 and uses RDKit 2025.09.3 to enumerate assignments. All 1,536
returned poses matched, including repeats. The largest difference
across four distances was below 4 × 10⁻¹⁵ Å, within the absolute
10⁻¹² Å summation tolerance. See the [audit](../reports/zinc-audit.json).
Twelve corruptions were rejected. A valid oxygen exchange was
accepted and an explicitly shortened result retained its missing slot.

Use the comparison environment, Java 21, Gson 2.11.0 and the three
bound JARs. Keep all downloaded files and captures local. Use fresh
archive and output directories. The follow-up analysis requires
the raw captures.

```bash
mkdir "$archive"
for fmt in pdb cif
do
  curl -fsSL "https://files.rcsb.org/download/3HS4.$fmt" -o "$archive/3HS4.$fmt"
done
curl -fsSL https://files.rcsb.org/ligands/download/AZM.cif -o "$archive/AZM.cif"
python scripts/zinc_capture.py "$archive" "$out" "$gson" "$pin" "$master" "$combined" --workers 2
python scripts/test_zinc_compare.py "$archive" "$out/pin-detached-cif-0-CHEMPLP-0-ea-1.jsonl"
python scripts/zinc_compare.py "$archive" "$out" | cmp - reports/zinc-poses.json
python scripts/zinc_audit.py "$archive" "$out" reports/zinc-poses.json | cmp - reports/zinc-audit.json
```
