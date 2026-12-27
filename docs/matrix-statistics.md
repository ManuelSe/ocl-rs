# Matrix statistics and reductions

[MatrixStatisticsTest](../validation/java/src/test/java/MatrixStatisticsTest.java)
covers [Matrix](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/calc/Matrix.java).
Run `python3 scripts/project.py test-java` to exercise pinned behavior.

The columns (1,2,3) and (6,4,2) have means 2 and 4, sample variances
1 and 4, covariance −2 and correlation −1. Row permutation and translation
preserve covariance. Scaling both columns by −5 preserves correlation.
Normalization divides by the column standard deviation, substituting
Float.MIN_VALUE for zero. Standardization also centers the input and
gives NaN for a constant column. These behaviors are recorded separately.
Additional checks cover medians, trace, sum of squares, upper-triangle
order, NaN exclusion from triangle sums and legal random tie positions.
No particular random permutation or frequency is required.

For **matrix-007**, getMinRowsPosCol writes the latest entry below
Double.MAX_VALUE but never updates the comparison value. For the
243 length-five rows over −1, 0 and 1, it returns column four every
time. A strict scan must retain the first minimum. Check both the column
and value and compare the separate minimum accessors. The draft's
example and both expectation sets were run on the pin, 2026.12.2,
4a80692d, the isolated correction and the cumulative snapshot. All ten
runs of seven tests matched the required outcomes.
