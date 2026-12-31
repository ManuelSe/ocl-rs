# Narrow scales with large offsets

The [translation test](../validation/java/src/test/java/ScaleOffsetTest.java)
uses eight-unit intervals on the negative axis. At this width the
increment is one. An integral negative lower bound is included,
and the upper bound is excluded. Shifting the interval that starts
at −2,147,483,648 two units to the left loses the first two labels.
At −3,000,000,000 the result is empty.

The tick index is narrowed to int after the scale has been normalized.
A positive offset can cause a wrap to the negative end of the range.
On the pin, 4a80692d, 46b34fc3 and the combined tree 35d83f74, two
separate processes with a 24 MiB heap exhausted it before a result
could be returned. The linear interval was 3 to 3.00000001. The
logarithmic interval was 0.5 to 0.500000001 in base-ten exponents.
The isolated and integrated changes gave nine and seven labels
respectively. Keep these positive reproductions out of the ordinary
suite. The negative case tests the same conversion safely.

## Independent checks

The [panel](../validation/differential/ScaleGrid.java) records each
string, value and fractional position. The [comparison](../scripts/scale_grid.py)
uses exact integer enumeration for widths 5 to 9 and sixty decimal
digits for the logarithmic intervals. No tick was inferred from
the candidate outputs.

* Moving the lower bound zero through 63 units below the signed
  minimum gave 315 discrepancies in 320 intervals on the parent.
  All 320 matched after the change. The positive controls above
  the maximum also matched on all 320 intervals. A positive origin
  on the grid is skipped, as in the existing implementation.
* Forty-nine narrow log windows spanned 49 decades. The displayed
  ticks matched every independently computed multiple of the
  decimal step. For 288 nearly coincident linear windows the values
  stayed ordered and distinct. The log window from zero to the
  smallest positive double had coincident antilogs and gave no ticks.
* Across 2,205 ordinary linear and 637 ordinary logarithmic
  intervals, all outputs were byte-identical across the seven builds
  and both assertion modes. These are preservation checks.
  [Summary and digests](../reports/scale-offset.json).

A long counter alone still reached the sixteen-digit assertion in
DoubleFormat on 3 to 3.000000000000004. The proposal switches to
decimal stepping for intervals at risk of integer overflow. Text
may use scientific notation there. No callers were identified
within the pinned library. This is a plotting utility. There is no
demonstrated effect on chemistry. The local draft is S2-A.
The change does not promise support for arbitrary nonfinite axis limits.

## Replay

Use Bash with Java 21 and a fresh work directory. Provide JAR paths
in the associative array builds. The pinfix classpath prepends
the modified ScaleLabelCreator class to the pin. Use 4a80692d for
current26, 46b34fc3 for master, 35d83f74 and d3574be8 for the two
combined trees. Run the extended cases only on the repaired versions.

```bash
javac -proc:none -d "$work" -cp "${builds[pin]}" validation/differential/ScaleGrid.java
for build in pin current26 master union79 pinfix scale-001 union80
do
  args=()
  case "$build" in pinfix|scale-001|union80) args=(repaired) ;; esac
  for flag in ea da
  do
    timeout 20 java -"$flag" -Xmx48m -XX:ActiveProcessorCount=1 -cp "$work:${builds[$build]}" ScaleGrid "${args[@]}" >"$work/$build-$flag.panel"
  done
done
python3 scripts/scale_grid.py "$work" | cmp - reports/scale-offset.json
```
