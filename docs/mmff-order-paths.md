# MMFF state, report and derivative order · 2026-12-29

[The differential probe](../validation/differential/MmffOrderPaths.java)
supports pooling A and B for review. Correcting atom order puts a stretch
back at its equilibrium length and exposes duplicate report IDs. D can be
reviewed separately. Its effect on the isolated derivative and strain
checks was unchanged across all four combinations of A and B.

| Key | Local draft on `4a80692d` | Scope |
| --- | --- | --- |
| A | force-group-009 · `abf74aa7` | [Input order](mmff-inputs.md) and [stationary starts](mmff-initial-minimum.md) |
| B | force-group-010 · `85ec7369` | [Row numbering](mmff-detail-rows.md), [atom references and hydrogen filtering](mmff-constraint-geometry.md) |
| D | docking-group-013 · `2950ceeb` | [Current coordinates](docking-strain.md) and [unscaled derivatives](dock-cartesian.md) |

## Small reproduction

The following was compiled with `javac --release 8` and run with assertions
on the pin, release, parent, A, B, A+B, A+B+D and union58.

```java
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94;

class WaterRows {
    public static void main(String[] args) throws Exception {
        String table = ForceFieldMMFF94.MMFF94;
        ForceFieldMMFF94.initialize(table);
        StereoMolecule m = new StereoMolecule();
        int h = m.addAtom(1), o = m.addAtom(8), k = m.addAtom(1);
        m.setAtomX(h, 1);
        m.setAtomY(k, 0.969);
        m.addBond(o, k, 1);
        m.addBond(o, h, 1);
        ForceFieldMMFF94 f = new ForceFieldMMFF94(m, table);
        StringBuilder rows = new StringBuilder();
        System.out.println(f.getTotalEnergy(rows, false));
        System.out.print(rows);
    }
}
```

| Build | Energy (kcal/mol) | IDs |
| --- | ---: | --- |
| Unmodified builds and B | 117.61634332243514 | 1, 2, 3, 4 |
| A | 3.377229527388711 | 1, 2, 2, 3 |
| A+B, A+B+D and union58 | 3.377229527388711 | 1, 2, 3, 4 |

The oxygen is at the origin and the bonds are perpendicular. On the
parent, the interaction terms are built after sorting the atoms but the
coordinate vector is captured before sorting. The apparent angle is
44.098° and the first stretch spans the two hydrogen sites. A restores
90° and a length of 0.969 Å. This stretch contributes exactly zero. Its
report row still needs an ID, which B supplies.

## Ordered controls

Six atom orders, two bond orders, three MMFF tables, six length pairs,
two orders of calling the detailed and plain totals, and four input
states (fresh, neighbors, rings and CIP) give 1,728 trials. Both totals
must be identical. Geometry requires exact internal and caller coordinate
orders and agreement within 10⁻¹⁰ kcal/mol with the [independent water
formula](mmff-inputs.md). Numbering requires one consecutive ID per
reported term. Joint requires both.

| Applied changes | Geometry | Numbering | Joint | All atoms fixed, success | Filtered restraint rows |
| --- | ---: | ---: | ---: | ---: | ---: |
| None or D | 1,440 | 648 | 480 | 0 | 0 |
| A or A+D | 1,728 | 576 | 576 | 1,728 | 0 |
| B or B+D | 1,440 | 1,728 | 1,440 | 0 | 1,728 |
| A+B, A+B+D or union58 | 1,728 | 1,728 | 1,728 | 1,728 | 1,728 |

The unmodified pin `8b796f0e`, release 2026.12.2 and parent `4a80692d`
gave the same counts. The union58 jar SHA-256 begins `1ceac34aed06`.
These are repeated checks on synthetic geometry, with no prevalence claim.

* An explicit `setState` in force-field order isolates subsequent checks
  from the constructor. All coordinates remain unchanged when all atoms
  are fixed. Two oxygen restraints at displacements 0 and 1 Å with k = 4
  and zero radius must total 2 kcal/mol and identify atom 0 twice. An
  intervening hydrogen restraint must disappear in the filtered report.
* Water derivatives use centered differences of the independent formula
  at 10⁻⁵ and 10⁻⁶ Å on all nine components. The existing minimizer
  accumulator is checked with its 0.1 or 0.01 scaling for this panel.
  When D is present, the unscaled derivative is also added to an array
  prefilled with 3.25. The largest absolute error was 1.14 × 10⁻⁷
  kcal/mol/Å against a bound of 10⁻⁶. All 1,728 cases passed per build.
* The separate Cl–Cl panel uses no receptor atoms. A single known stretch
  supplies the energy and its derivative. Above each cutoff the full
  derivative must be added to a nonzero accumulator. The ChemPLP report
  must use the current coordinates both before and after evaluating the
  gradient. Without D, 7/18 slopes and 4/12 pre-score reports matched.
  With D, 18/18 slopes and 12/12 reports matched. All score-first controls
  passed. No search or binding predictions are involved.

## Local reproduction

Use JDK 21, an unmodified `PIN` jar, the `PARENT` jar and a local `OCL`
Git repository containing the three commits. In Bash, vary the list in
the loop to build subsets. Every pair in both orders and the triple in
all six orders yielded identical sources for the same subset.

```bash
set -eu -o pipefail
out=$(mktemp -d)
base=4a80692d978b4b6fa38967e702209d8f57c986aa
heads=(abf74aa7 85ec7369 2950ceeb)
paths=$(for head in "${heads[@]}"; do git -C "$OCL" diff --name-only "$base" "$head"; done | sort -u)
git -C "$OCL" archive "$base" $paths | tar -xC "$out"
for head in "${heads[@]}"
do
    git -C "$OCL" diff "$base" "$head" | patch -s -p1 --fuzz=0 -d "$out"
done
javac --release 8 -proc:none -cp "$PARENT" -d "$out/bin" $(find "$out/src" -name '*.java')
javac -proc:none -cp "$PIN" -d "$out" validation/differential/MmffOrderPaths.java
java -ea -cp "$out:$PARENT" MmffOrderPaths observe
java -ea -cp "$out:$out/bin:$PARENT" MmffOrderPaths
```

Use `mmff` to require A+B outcomes while observing the separate D results.
That mode rejected the parent, A and B individually and passed A+B.
Default strict mode passed A+B+D and union58.

On each of the eleven builds, 16 focused JUnit methods passed with
the respective expectation switches in isolated test copies. They were
the four classes `MmffInputOrderTest`, `InitialMinimumTest`,
`MmffDetailNumberTest`, `MmffConstraintGeometryTest`, plus
`DockCartesianTest.belowCutoff` and the `chlorineControl` and
`stretchedBond` methods of `DockingStrainTest`. The full suite is
reserved for integration. This standalone comparison leaves the Java
reference evidence and coverage counts unchanged.
