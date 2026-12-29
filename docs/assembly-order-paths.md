# PDB assembly interaction check · 2026-12-29

[AssemblyOrderPaths](../validation/differential/AssemblyOrderPaths.java) checks
the joint behaviour of five [assembly findings](pdb-assembly.md) on synthetic
fixed-column PDB records. Pooling the following three drafts is recommended
for review at S3-B. The highest consequence here is loss of a coordination
edge and splitting a ligand. Confidence in the proposed interpretation is
limited by the water and protonation heuristics. No scientific exception or
change to the pinned observations has been approved.

| Key | Local draft at common parent `4a80692d` | Change |
| --- | --- | --- |
| H | pdb-006 · `5db71a80` | Check all implicit H directions for a collision |
| M | pdb-group-007 · `8e3427ce` | Merge a ligand metal in either serial order and classify the result by its assigned group |
| W | pdb-group-011 · `27ee6aa3` | Use the two-sided angle window and inspect the neighboring water's eligibility |

## Why the order matters

`PDBFileParser.parse` and `PDBFileEntry.extractMols(detach, assign)` are
called afresh for each assembly. The defaults are false and true respectively.
`StructureAssembler` merges metal contacts before assigning eligible waters
to protein. A remaining solvent skips ligand bond construction. Charge
adjustment for a new metal bond requires that both endpoints already share a
molecule.

* **H and M.** With N before Zn, the parent returns the C–N fragment and
  Zn separately. M restores the zero-order edge. At the second H direction
  the resulting N still has charge 0 and two implicit H unless H is included.
  The two sites are related by a 120° rotation around C–N. Both fall inside
  the existing π/5 collision criterion at their respective H positions. The
  same adjustment to −1 and one implicit H is expected for either site.
  A third, clear direction keeps charge 0 and two H. This checks consistency
  of the heuristic. It cannot establish the physical protonation state.
* **M and W.** Three oxygen neighbors at roughly 2.73 Å subtend 120°, 90°
  and 90° at the water oxygen. Only one angle is inside 111° ± 15°. In the
  other close-contact case two protein oxygens and a second water form three
  120° angles. The second water has no protein neighbors and cannot qualify.
  With assignment enabled the parent moves the central water into protein
  in both cases. W alone can leave Zn in an unbonded solvent when water is
  first in the residue. M and W together retain one Zn–O ligand in either
  order. With distant Zn the low-angle water remains solvent. Three protein
  neighbors at 120° still promote water when assignment is enabled.

The probe varies serial order, reversal of parsed records, both extraction
flags, translation by (5, 5, 5) Å and four post-extraction helper levels
(neighbors, rings, parities and CIP). Each of five close contacts also varies
reciprocal metal CONECT records versus inferred contacts. Neither distant
control supplies a metal link. OCL frame coordinates are translated before
the PDB Y and Z sign reversal. Atom serials, elements, residues, grouping,
absence of covalent-ligand flags, typed edges, bond orders, charges and H
counts are checked exactly. Coordinates must agree within 10⁻⁶ Å per axis.
No result category changed with helper level or translation. A helper
refresh after extraction cannot recreate a missing intergroup edge.

## Results

Counts are successful checks against the proposed expectations. A trial can
expose several symptoms and is counted once. The rows are transformations
of seven input geometries and should not be used to estimate prevalence.

| Build | Amine / 768 | Close water / 512 | Distant Zn / 256 | Total / 1,536 |
| --- | ---: | ---: | ---: | ---: |
| Pin `8b796f0e`, release 2026.12.2 `fca222ea`, parent `4a80692d` each | 256 | 128 | 192 | 576 |
| H | 384 | 128 | 192 | 704 |
| M | 512 | 256 | 192 | 960 |
| W | 256 | 256 | 256 | 768 |
| H + M | 768 | 256 | 192 | 1,216 |
| H + W | 384 | 256 | 256 | 896 |
| M + W | 512 | 512 | 256 | 1,280 |
| H + M + W | 768 | 512 | 256 | 1,536 |
| Combined draft build `union53` (jar SHA-256 prefix `8fabab2cb12a`) | 768 | 512 | 256 | 1,536 |

## Reproduction

Use JDK 21 with `PIN` and `PARENT` pointing to the corresponding unmodified
jars. Set `OCL` to a local Git repository containing the three draft commits.
Run from the project root in Bash. Repeat with subsets by removing entries
from the loop. All six application orders gave identical Java sources.

```bash
set -eu -o pipefail
out=$(mktemp -d)
base=4a80692d978b4b6fa38967e702209d8f57c986aa
chem=src/main/java/com/actelion/research/chem
assembler=$chem/io/pdb/parser/StructureAssembler.java
water=$chem/interactions/statistics/WaterInteractionHelper.java
git -C "$OCL" archive "$base" "$assembler" "$water" | tar -xC "$out"
for head in 5db71a80 8e3427ce 27ee6aa3
do
    git -C "$OCL" diff "$base" "$head" | patch -s -p1 -d "$out"
done
javac -proc:none --release 8 -cp "$PARENT" -d "$out/bin" "$out/$assembler" "$out/$water"
javac -proc:none -cp "$PIN" -d "$out" validation/differential/AssemblyOrderPaths.java
java -ea -cp "$out:$PARENT" AssemblyOrderPaths observe
java -ea -cp "$out:$out/bin:$PARENT" AssemblyOrderPaths
```

Observation mode reports deviations. Strict mode failed on the parent as
expected and passed on both combined builds. Ten targeted methods of
`PdbAssemblyTest` (excluding the four bridge and reuse tests) passed on all
five builds using the tracked PIN setting for the three unmodified builds
and an isolated PIN=false copy for both combined builds. The worktree
`python3 scripts/project.py test-java` run passed all 14 PDB assembly tests
before the suite reached its 120-second fork timeout. Full verification is
handled at integration. The standalone probe is outside the coverage counts.
