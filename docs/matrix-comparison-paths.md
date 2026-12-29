# Matrix comparisons and selected row values

[MatrixComparisonPaths](../validation/differential/MatrixComparisonPaths.java)
checks the public [Matrix](../upstream/openchemlib/src/main/java/com/actelion/research/calc/Matrix.java)
and [MatrixFunctions](../upstream/openchemlib/src/main/java/com/actelion/research/calc/MatrixFunctions.java)
methods together. The six local revisions below were tested against
4a80692d. All 64 subsets gave identical sources in forward and reverse
application order. Each changed source was compiled with Java 8 API
checks. The probe uses JDK 21.

| Revision | Draft before pooling | Suggested scope |
| --- | --- | --- |
| 15927754 | matrix-group-005 | Comparison and dimensions |
| fd968491 | mfun-group-001 | Comparison and dimensions |
| 4d0e95f7 | matrix-group-007 | Selected rows |
| 51913ff2 | matrix-group-009 | Selected rows |
| 2fd23687 | mfun-003 | Selected rows |
| 8493bd26 | matrix-group-011 | Table formatting |

The proposed comparison and selection groups both carry S2-C. The
paired missing value policy and what to return for a nonpositive
maximum require review. Formatting remains S1-B. No extra discrepancy
is registered for combining existing findings.

## Quantitative comparison

Use all 2,401 ordered pairs of two-element rows over −2, negative
zero, positive zero, 2, both infinities and NaN. The finite nonzero
differences exceed the built-in row tolerance. The explicit tolerance
is zero for matrix and column comparisons.

The row and matrix proposals follow Java primitive equality on these
inputs. The column proposal keeps the earlier convention that two
missing values in the same position agree. This deliberate difference
affects 17 pairs. Each position has eight equal numeric pairs including
the two orders of opposite signed zeros. With matching NaNs there are
nine pairs, giving 9² − 8² = 17. This is a policy choice to disclose
when reviewing the proposals together.

On the parent, 377 pairs disagreed with the row rule, 377 with the
approximate matrix rule and 360 with the column rule. All three
counts went to zero with the two comparison changes together. Exact
matrix equality and equal-width vector membership passed throughout.

Use all 36 dimensions from one through six for a truncated identity
matrix. A rectangle cannot be symmetric. A vector containing the first
one followed by zeros can match the first row only at the correct
width. For two numeric lines, the counts must agree. The three checks
each failed on 30 inputs on the parent and passed after correction.
The actual Cholesky caller checks squareness before symmetry and
retained its existing behavior on all 36 inputs.

## Selecting a signed row

Train on (x, 1) and (y, −1), with x and y ranging from −8 to 8. Query
with (q, 0), where q is ±1. The first Tanimoto score is
qx / (x² + 2 − qx), and likewise for y. Compare the rational scores by
cross multiplication and retain the first maximum. Check all 578
combinations. The batch overload calls the single-result overload.
Combining a selected index with row2Matrix and getColAsInt is a public
API exercise. No internal caller using that full sequence was found.

| Changes | Missing or incorrect integer rows | Wrong rows among newly returned nonpositive matches |
| --- | ---: | ---: |
| Parent | 469 | 162 absent |
| Score selection only | 414 | 107 |
| Score and requested row | 414 | 107 |
| Score and integer conversion | 268 | 70 |
| Requested row and integer conversion | 162 | 162 absent |
| All three | 0 | 0 |

For example, (−1, 1) and (−8, −1) score −1/4 and −8/74 for q = 1.
The second row should be selected. The parent gives index −1. After
the score change alone the index is 1, but the extracted values are
(0, 1). With the row fix they are (−7, 0). The correct (−8, −1)
requires the integer conversion fix too.

The ranked score passed on every input. The single-result overload
missed 162 rows, and 128 batch scores were wrong. The other 34 missing
matches had a correct numeric score of zero by coincidence. Starting
instead with signed byte rows and the independently selected index
gave 578 failures on the parent, 268 after the storage and conversion
change alone, and none when row selection was corrected as well.

## Reporting and replay

Row labels were read back as numeric first fields. In all 36 shapes
the original formatting failed this check. With column labels, tab
counts failed on 30 shapes while the whitespace reader could still
recover all 36 data blocks after skipping the header. The formatting
change alone resolved both issues. No other subset changed these
counts. Separators outside whitespace were excluded from the reader
test.

Supply a JAR or compiled overlays followed by their parent JAR as CP.

```sh
out=$(mktemp -d)
javac -proc:none -cp "$CP" -d "$out" validation/differential/MatrixComparisonPaths.java
java -ea -Xmx192m -cp "$out:$CP" MatrixComparisonPaths observe
java -ea -Xmx192m -cp "$out:$CP" MatrixComparisonPaths
```

Observation summaries agreed on 8b796f0e, 2026.12.2 and 4a80692d.
The strict check rejected the parent and passed on the six changes
and the combined tree 84514cff. The 55 methods in the storage,
statistics, transform, format and functions suites were run in
both recorded and corrected modes on the 64 subsets and four
comparison builds. All 7,480 method outcomes matched the expected
failure lists. The combined tree also includes the separate negative
pivot and CSV lifetime fixes. No tolerance or accepted observation
was changed.
