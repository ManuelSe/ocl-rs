# Combining all seven MMFF94 terms

[Protocol](ccd-field-design.md) · [Whole-field report](../reports/ccd-field.json)

The public force field was evaluated twice per presentation on 1,797
complete CCD structures. Defaults used a 100 Å cutoff. The second
evaluation used a 4 Å cutoff, a distance dielectric and constant 2.
Total energies were checked at the stored state and through the
explicit coordinate overload. Both calls to addGradient had the same
effect and the input state was preserved. All six JVMs completed.
An early comparison started while the final capture was being written.
Its input check rejected the changed file. Both analyses after capture
matched byte for byte.

## Java comparison

Each column covers both insertion orders. Counts are numbers outside
the protocol limit. Each energy or scale has 3,594 comparisons per
column. Each derivative row has 351,054.

| Build and quantity | Defaults | Short cutoff |
| --- | ---: | ---: |
| Pin, filtered energy | 3,560 | 3,560 |
| Pin, returned gradient scale | 26 | 14 |
| Pin, recovered derivative components | 14,896 | 14,134 |
| Master, filtered energy | 3,560 | 3,560 |
| Master, scale or derivative components | 0 | 0 |
| Combined candidate, any quantity | 0 | 0 |

All full energies agreed. Before insertion-order repeats, 20 of the
3,594 fields needed a second scaling and 3,574 used just 0.1.
The pin reports the wrong scale on precisely the 20, counting both
orders separately in the table. Affected derivative counts also
include [near-planar torsions](ccd-quartet.md). Both prior corrections
[246](https://github.com/Actelion/openchemlib/pull/246) and
[253](https://github.com/Actelion/openchemlib/pull/253) are on
46b34fc3. The hydrogen filter remains in local review. These results
measure three existing discrepancies in the assembled field.

## D22

The RDKit 2025.09.3 default calculation agreed on every total
energy. Of 175,527 Cartesian components, 20 exceeded the same bound.
All were on D22. The maximum scaled error was 1.04e−9 or less. These
remain recorded as failures in the external comparison.

Switching the seven contributions on individually isolated torsion.
In a [follow-up calculation](../reports/d22-diagnostic.json), the
paths (17,0,1,20) and (36,9,10,38) each had absolute sine about
1.30e−8. The [RDKit torsion implementation](https://github.com/rdkit/rdkit/blob/Release_2025_09_3/Code/ForceField/MMFF/TorsionAngle.cpp#L155-L167)
obtains sine magnitude from the cosine and branches near zero.
At this distance from planarity the cosine can round to an endpoint.
The observed residual matches omission of these two derivative
contributions. Subtracting them from the residual reduced its maximum
absolute component from 1.11e−8 to below 2.41e−15 kcal/(mol Å).
This is a numerical diagnosis without tracing RDKit internals.

For the 24 coordinates on those eight atoms, independently differentiate
the sum over all 138 torsions using 64-digit decimal arithmetic on
plane normals and centered differences at 1e−12 and 5e−13 Å. Both
steps agreed within 1e−24. Maximum absolute disagreement with the
analytic projection was below 1.78e−15. No reference values or
thresholds were changed.

## Repeat

Follow the [pair setup](vdw-grid.md). Compile CcdTerms once. Use each
corresponding JAR for LABEL pin, master and union with the same OUT.

```sh
for mode in ea da
do
  java -"$mode" -cp "$OUT:$JAR" CcdTerms "$OUT/structures" "$OUT/$LABEL-$mode.field" field
done
cmp "$OUT/$LABEL-ea.field" "$OUT/$LABEL-da.field"
```

After all six captures finish, repeat both comparisons. The field
checker exits one on any recorded mismatch. Require an exact match
of its report including all failures.

```sh
python scripts/test_ccd_field.py
for mode in ea da
do
  status=0
  python scripts/ccd_field.py "$CCD" "$OUT"/{pin,master,union}-"$mode".field > "$OUT/field-$mode.json" || status=$?
  test "$status" = 1
  cmp "$OUT/field-$mode.json" reports/ccd-field.json
  python scripts/d22_diagnostic.py "$CCD" > "$OUT/d22-$mode.json"
  cmp "$OUT/d22-$mode.json" reports/d22-diagnostic.json
done
```
