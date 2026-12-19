# Matrix reductions

[MatrixAuditTest](../validation/java/src/test/java/MatrixAuditTest.java)
uses dimensionless, exactly representable input values and zero-based indices.
The two issues reproduce on 8b796f0e and 9cb9923f. Run the integrated tests
with `python3 scripts/project.py test-java`. The independent controls and
observed results are kept separate for review.

## matrix-001 · Maximum of nonpositive values

The maximum of rows (−8,−6), (−2,−9), (−4,−3) is −2. A second case
(−1,0) has maximum zero. In both cases getMaximumValue returns the smallest
positive double, which occurs in neither input. The [initial candidate](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/calc/Matrix.java#L1438-L1448)
is Double.MIN_VALUE. No input replaces it. The separate getMax method
returns the correct maximum. Both methods give 9 on the sign-reversed
first matrix. The SimPLS callers compare with an upper threshold. These
cases establish a public method error without demonstrating changed predictions.

## matrix-002 · Selected row means

Select rows 0 and 2 of the same three-row matrix. The column sums −12 and
−9 divided by two yield −6 and −4.5. Direct averaging of the extracted
submatrix confirms both values. Both row orders instead yield −4 and −3
through getMeanCols(indices). The underlying [getMeanCol overload](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/calc/Matrix.java#L1522-L1531)
divides by the full matrix height. Selecting all rows succeeds. Selecting
one row from three identical rows of 9 gives 3, violating preservation
of a constant. The scalar and vector paths share one cause. Empty selections
and nonfinite data are outside the scope of both findings.
