# Summary statistics and automatic intervals

[SummaryStatisticsTest](../validation/java/src/test/java/SummaryStatisticsTest.java)
exercises [StatisticsOverview](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/calc/statistics/StatisticsOverview.java).
Run `python3 scripts/project.py test-java`. Mean and standard deviation
are consumed by AnalyticalParameterCalculatorSVM. A change for a narrow
sample may therefore change a fitted model.

The ordered integers 1 through 5 give mean and median 3 and sample
variance 10/4. All constructor families, decimal formatting, rank
selection, nonfinite flags and explicit clipping are covered.
Reading a quartile sorts the backing array. Appending to a trimmed
array exposes doublearray-002 and is linked to that correction.

- **statistics-001**. The sign of the padding excludes both negative
  endpoints. Narrow inputs can also return zero summaries and no
  histogram. Use the endpoint magnitudes and widen a span at or
  below Matrix.TINY08 by that amount at each end. Retain the error
  on caller-supplied equal bounds.
- **statistics-002**. Repeat each calculation, then switch binning
  methods and widen the interval. Each outlier count belongs to one
  evaluation.
- **statistics-003**. Integer bins leave the extrema at their initial
  zeros. As with continuous bins, use the full sample.
- **statistics-004**. Casting after adding one half changes even exact
  negative integers. Use floor after the shift, preserving positive
  results and rounding half ties toward positive infinity.
- **statistics-005**. The public fractional rank accepts zero. At one
  it reads past the sample. Returning the maximum is proposed for this
  undocumented endpoint. No production caller of the public overload
  was found. Keep all interior ranks including the existing even-sample
  averaging rule.
- **statistics-006**. An average of two identical finite values must
  equal that value. Halve first only when the sum overflows, retaining
  subnormal and cancellation controls.

A separate sweep of all 66 integer endpoint pairs from −5 to 5 used
the endpoints and midpoint times 1, 1e−12, 1e−6 and 10,000 with
1 through 20 bins. Require total frequency three, no outliers and
mean within 1e−12 times the scale of the midpoint. The pin, next
release and snapshot each missed 4,180 accounting checks and 1,400
means in 5,280 trials. The isolated interval patch passed all trials.
This exercise does not cover overflowing ranges, empty or nonfinite
inputs, or select a unique padding rule. Review is pending.
