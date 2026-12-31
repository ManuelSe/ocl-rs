# MMFF94s on the development force-field panel

[Protocol](ccd-static-design.md) · [Measurements](../reports/ccd-static.json)
· [MMFF94 baseline](ccd-field.md)

## Effect of the static parameters

In the 1,797 complete acyclic records, 7,084 torsion paths and
2,142 out-of-plane contributions changed coefficients. Each family
affected 464 records. Atom types agreed. Substituting standard
coefficients for the static ones at the default cutoff put 462 total
energies, 346 filtered energies and 19,349 derivative components outside
the prespecified bounds. Those derivative changes affected 459 records.
A separate N-ethylformamide control checks both signs of the nitrogen
out-of-plane parameter and two torsion rows.

## Results

Both assertion modes gave identical captures and comparator reports.
The pilot of the original MMFF94 driver path was byte-identical to
the previous pin capture. For MMFF94s, each column includes both
insertion orders, with 3,594 comparisons per scalar quantity and
351,054 components per derivative vector collection.

| Quantity outside the bound | Default | 4 Å cutoff |
| --- | ---: | ---: |
| Full energy on any Java build | 0 | 0 |
| Filtered energy on pin and master, each | 3,560 | 3,560 |
| Scale on pin | 26 | 14 |
| Derivative components on pin | 14,896 | 14,134 |
| Scale and derivative components on master | 0 | 0 |
| Any quantity on combined proposals | 0 | 0 |

The same [filter and scaling differences](ccd-field.md#java-comparison)
remain visible. Master is 46b34fc3. The combined build is d3debd07d.
On the combined build the largest scaled component error was below
2.82e−14. Across the two settings, before order repeats, 20 fields
required a second scaling.

The direct RDKit comparison matched every total energy. It exceeded
the gradient bound on 20 components of D22. The largest scaled residual
was 1.04e−9 or less. All 138 torsion triples and three plane coefficients
for D22 are identical for MMFF94 and MMFF94s. The prior
[near-planarity investigation](ccd-field.md#d22) applies here. No
tolerance was changed and the full comparator still returns failure.

## Repeat

Use the [same environment and structure file](vdw-grid.md).
Compile [CcdTerms](../validation/differential/CcdTerms.java) against
the pin. Set OUT to the driver directory and JAR to each of the three
builds, with LABEL set to pin, master or union.

```sh
for mode in ea da
do
  java -"$mode" -cp "$OUT:$JAR" CcdTerms "$OUT/structures" "$OUT/$LABEL-$mode.field-s" field-s
done
cmp "$OUT/$LABEL-ea.field-s" "$OUT/$LABEL-da.field-s"
```

Once all six captures are complete, check the entire report, including
the nonzero findings. CCD points to the development reference JSONL.

```sh
python scripts/test_ccd_static.py
python scripts/test_ccd_field.py
for mode in ea da
do
  status=0
  python scripts/ccd_static.py "$CCD" "$OUT"/{pin,master,union}-"$mode".field-s > "$OUT/$mode.json" || status=$?
  test "$status" = 1
  cmp "$OUT/$mode.json" reports/ccd-static.json
done
```
