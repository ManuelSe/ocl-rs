# Fixed-pose assignments in 3PTB

The [3PTB archive entry](https://www.rcsb.org/structure/3PTB) contains
trypsin with benzamidine at 1.70 Å resolution. The two coordinate files
were retrieved on 2026-12-31 under the [wwPDB archive terms](https://www.wwpdb.org/about/usage-policies).
This is a development example. Keep it out of any held-out evaluation.
All test perturbations and bond assignments below are synthetic. The
study measures agreement with a distance rule, with no prediction of
affinity or pose recovery.

## Coordinate checks

The [comparator](../scripts/crystal_pose.py) pins the SHA-256 of each
input. It reads fixed-width PDB fields and the simple atom_site rows
specific to this mmCIF snapshot. Both source sequences must contain
the same 1,701 records after excluding the format-specific serial IDs.
The [probe](../validation/differential/CrystalPose.java) reports both
readers' serial numbers, atom and residue names, author chain and residue
numbers, elements, hetero flags and Cartesian coordinates. Check the
PDB convention (x, −y, −z) and mmCIF convention (x, y, z) exactly in Å.
Undo the proper rotation before comparing structures. Map the nine
heavy atoms of BEN by atom name.

## Assignment rule

Use alternating single and double bonds around C1–C6 and attach
C(=N1)–N2 to C1. Vary the charge on N1 between 0 and +1, retaining
the explicit bond orders. No protonation or resonance choice is
inferred from diffraction. The OCL interaction type rule distinguishes
the substituted ring carbon, the exocyclic carbon and each N role.
The five remaining aromatic CH sites share one type. Verify that
partition independently of numeric type IDs.

Try all 120 permutations of these five sites. Keep the other four
positions fixed and minimize the sum of squared distances before
dividing by nine and taking the square root. A second comparison
preserves the aromatic ring graph and fixed N roles. It allows only
identity and reflection through C1 and C4. Neither calculation aligns
the poses. The 2 × 9 × 4 × 4 × 9 design crosses charges, cyclic storage
orders, quarter turns around C1, coordinate swaps and translations.

The swap of adjacent C2 and C3 alone gives zero type-assignment RMSD
but 0.660389 Å under the graph restriction. The N swap gives 1.068819 Å
under both rules. The type-based optimum was strictly lower in 2,106
of 2,592 poses, counting the repeated storage orders. This illustrates
the distinction between the documented calculation and a graph
automorphism. It gives no estimate of the frequency in natural poses.

The absolute 2 × 10⁻¹³ Å tolerance covers different operation orders in
the short binary64 sums and distances at this coordinate scale. Both
argument orders matched the exhaustive type assignment. The maximum
error was 4.45 × 10⁻¹⁶ Å rounded up. All three builds returned identical
captures with assertions enabled and disabled. Seven controls changed
a coordinate, serial, partition, pose label, forward score, reverse
score or record count. Each was rejected. See the [run summary](../reports/crystal-pose.json).

## Reproduce

Keep the two raw files locally. Use Java 21, Gson 2.11.0, the pinned
library, upstream 46b34fc3 and the combined proposal tree 18becf9a.
Use new directories for the archive and output.

```sh
mkdir "$ARCHIVE"
for fmt in pdb cif
do
    curl -fsSL "https://files.rcsb.org/download/3PTB.$fmt" -o "$ARCHIVE/3PTB.$fmt"
done
python3 scripts/crystal_pose.py "$ARCHIVE" "$OUTPUT" "$GSON" "$PIN" "$MASTER" "$COMBINED"
```
