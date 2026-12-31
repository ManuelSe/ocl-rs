# Inverse torsion histograms

**torsion-006, S2-A in local review.** On pin 8b796f0e, release
2026.12.2, proposal parent 4a80692d and master 46b34fc3 a histogram
generated for the opposite configuration is shifted by one bin.
This observation concerns the documented output of
[TorsionDB.getTorsionBinCounts](../upstream/openchemlib/src/main/java/com/actelion/research/chem/conf/TorsionDB.java).
Stored positive and negative rows retain their own distributions.

## Reference construction

The method documents centers at 0°, 5°, through 355°. Changing sign
maps a center a to −a modulo 360. On COD line 5682 the only peak
is zero and counts at 355°, 0°, 5° are 8, 127, 8. Reflection leaves
all three in place as a sequence. The pin returns 127, 8, 0. A second
check uses line 135, whose 36 entries are repeated after 180°.
[TorsionBinTest](../validation/java/src/test/java/TorsionBinTest.java)
checks both complete arrays, their direct lookups and cache stability.

Reversing the list is correct for a half-step grid with centers at
2.5°, 7.5° and so on. This alternative was considered in the
[earlier investigation](conformer-api.md). The statistical spline
samples at half steps, but its initBins iterates only the explicitly
stored torsion IDs. The patch leaves that input unchanged. Exact
signed lookups take priority over synthesis. No claim is made that
independently fitted mirror distributions must agree.

As an additional check, calculate the direction of the weighted mean
unit vector over each signed single-peak histogram. Use one turn per
period. Compare to the peak location under each convention with
circular absolute error. The [results](../reports/torsion-centers.json)
include all 332 full-period and 12 half-period single-peak rows.
Median errors on the full-period set were 0.637° and 2.569°
respectively. For the 83 positive full-period rows lacking an inverse
they were 0.373° and 2.5°. This is descriptive support. A circular
mean need not equal a fitted mode. The contract and the exact index
calculation determine the expected counts.

## Exhaustive check

The [probe](../validation/differential/TorsionBins.java) reads COD
files directly. It expands symmetric sectors as in the
[histogram audit](torsion-potential-grid.md), reflects full-circle
centers in degrees, then compares each count. Inverse reads precede
direct reads. The old half-step rule is counted separately.

| Generated period | Rows | Rows failing on pin | Unequal expanded counts | Rows failing after |
| --- | ---: | ---: | ---: | ---: |
| 360° | 300 | 300 | 2,835 | 0 |
| 180° | 23 | 23 | 806 | 0 |

All 7,382 directly stored histograms agreed. Independent review in a
separate worker reproduced both mismatch counts and confirmed the
raw example at line 4318 with counts 48, 127, 48. This engineering
cross-check does not constitute scientific release sign-off.

After setup, set JAR to a built library and OUT to an empty directory.
Run each mode in a fresh JDK 21 process. The probe prints the period,
number of generated rows, failures, differing slots and failures under
the half-step rule. It terminates with a reflection assertion when
any documented-grid comparison fails.

```sh
python3 scripts/torsion_centers.py
javac -proc:none -cp "$JAR" -d "$OUT" validation/differential/TorsionBins.java
data=upstream/openchemlib/src/main/resources/resources/cod
for mode in bins both staged
do
  java -ea -cp "$OUT:$JAR" TorsionBins "$data" "$mode"
done
```

All three modes gave the same results on the four unchanged versions
and combined tree bf73bb12. Both isolated 2094a2c33 and combined
tree f4223cc2 passed. The Java 8 example changed from 127 and 8 to
127 twice. Corrected and pinned tests gave opposite outcomes only
for reflected with assertions enabled and disabled. All 74 nearby
tests passed on the pin. The same 69 on the proposal parent and
46 on the combined base passed before and after, with identical
other outcomes. Early harness attempts used the wrong working
directory and then a classpath being rebuilt. The successful
comparisons ran from validation/java, with an isolated copy of the
rebuilt test classes for the last replay.

All 452 heads integrated in four orders, including 507 overlapping
pairs. The pending torsion-005 resource load retry has a separate
failure mode. The histogram patch only changes the generated index.
Custom callers expecting a half-step grid would see shifted counts.
No spline model, empirical data or stored histograms were modified.
