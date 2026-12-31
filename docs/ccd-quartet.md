# Four-atom MMFF94 terms on CCD trees

[Design and tolerances](ccd-quartet-design.md) · [Companion terms](vdw-grid.md)

Every presentation included 134,343 torsions and 16,605 out-of-plane
terms. Of the latter, 2,628 have zero coefficient. All coefficients
agreed exactly with RDKit 2025.09.3, including those from the five
incomplete structures. The remaining 1,797 records gave 7,188 fields
in both orders together and 702,108 Cartesian components. The reported
errors are comparisons to the independent projection calculation.

| Build | Torsion gradient mismatches | Filtered torsion energy mismatches |
| --- | ---: | ---: |
| [Pin](../reports/ccd-quartet/pin.json) | 13,016 components on 379 records | 3,560 totals on 1,780 records |
| [46b34fc3](../reports/ccd-quartet/master.json) | 0 | 3,560 totals on 1,780 records |
| [Combined bf73bb12](../reports/ccd-quartet/union.json) | 0 | 0 |

No further disagreements occurred. The same atom can be in several
torsions and records can occur in both columns. These counts measure
exposure in the development set to two known defects. All out-of-plane
checks passed. The maximum scaled gradient error there was below
1.96e−14. On the candidate, maximum scaled torsion gradient error was
below 7.37e−14. Direct Cartesian differences at two step sizes and
endpoint reversals check the projection derivatives separately.

## Isolated changes

* [PR 253](https://github.com/Actelion/openchemlib/pull/253) changes
  the derivative near a planar arrangement. Replacing just TorsionAngle
  on the pin with the master class changed only gradient components.
  Of [55,966 bitwise changes](../reports/ccd-quartet/gradient.json),
  the largest absolute change was 0.00036244 kcal/(mol Å) on NS0.
  All components outside the design limit were on atoms participating
  in near-planar terms. The discrepancy vanishes on master.
* Replacing only TorsionAngle on master with the class from the pooled
  force-group-007 draft 40244c0b reproduced the complete candidate
  capture. [Only the filtered torsion totals](../reports/ccd-quartet/filter.json)
  changed. For reversed 4RF, −73.73524 became 5.64900 kcal/mol.
  Both presentations now agree with the heavy-only reference.
  The force-019 change is pending review.
* A first overlay of TorsionAngle alone on the pin did not reproduce
  every byte of master. Vector3 on master also clamps a cosine to the
  unit interval. Substituting this class as well reproduced master
  exactly. [Before](../reports/ccd-quartet/clamp.json) and
  [after filtering](../reports/ccd-quartet/after.json), the isolated
  clamp affected only total and filtered energies by at most
  1.43e−14 kcal/mol in this study.

## Reproduction

Use the same classpath, input and output setup as in the
[companion replay](vdw-grid.md). Run these commands separately on
each build with LABEL set to pin, master or union. The checker returns
one after writing a report for the two builds with known mismatches.
Require exact report comparisons and matching assertion modes.

```sh
python scripts/test_ccd_quartet.py
for mode in ea da
do
  java -"$mode" -cp "$OUT:$JAR" CcdTerms "$OUT/structures" "$OUT/$LABEL-$mode" quartet
  status=0
  python scripts/ccd_quartet.py "$CCD" "$OUT/$LABEL-$mode" > "$OUT/$LABEL-$mode.json" || status=$?
  case "$LABEL-$status" in
    pin-1|master-1|union-0) ;;
    *) exit 1 ;;
  esac
  cmp "$OUT/$LABEL-$mode.json" "reports/ccd-quartet/$LABEL.json"
done
cmp "$OUT/$LABEL-ea" "$OUT/$LABEL-da"
```

For an isolated replay, compile just the indicated classes from
com/actelion/research/chem/forcefield/mmff with javac -proc:none
against the starting jar and put the new classes first on the
classpath. Compare original and overlaid binary files with
`python scripts/ccd_quartet_diff.py "$CCD" "$BEFORE" "$AFTER" torsionHeavy`
for the filter, substituting torsionGradient for the derivative and
both torsionTotal and torsionHeavy for the clamp. Any other changed
field is rejected. All four comparisons matched across assertion
settings. This study does not evaluate minimized conformations or
establish the accuracy of the underlying model.
