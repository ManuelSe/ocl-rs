# Histogram accounting and boundaries

[HistogramTest](../validation/java/src/test/java/HistogramTest.java)
checks the array and [matrix implementations](https://github.com/Actelion/openchemlib/tree/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/calc/histogram).
Run `python3 scripts/project.py test-java`. The matrix bins use
half-open intervals. The last generated interval is extended by
0.0001 of a bin width to retain the maximum. Histogram applies
its own range padding of one part per million.

- **histogram-001**. Reversing the sign of 1, 2, 2, 9 loses the
  endpoints when the padding moves inward. Retain both samples
  using magnitudes for each endpoint. For a zero upper endpoint use
  the magnitude of the lower value or a unit scale for all zeros.
  This last choice is provisional. Confirm all three samples fall
  within the array and matrix histograms for the 66 integer ranges
  with endpoints from −5 to 5 and one through sixteen bins.
- **histogram-002**. Fresh frequencies must add up to the new sum on
  each initialization, including when the final input is empty.
- **histogram-003**. Ranges ending just below the first bin count
  that bin through truncation towards zero. Keep whole-bin behavior
  for intersecting ranges.
- **histogram-004**. Multiplying the bin width by the number of bins
  should recover the padded range. The pin returns the reciprocal.
  The internal assignment scale stays unchanged. No production use
  of the getter was located. External callers may rely on its units.
- **histogram-005**. Counting the raw input again with a second upper
  extension admits 4.00005 past the stored maximum of 4.000004.
  Verify the frequency row against stored counts even after the
  caller changes the original input. The sample at 1.5 avoids the
  small shift of the first interior boundary.
- **histogram-006**. The exact final edge of hand-supplied intervals
  falls outside the half-open domain. The float path skips it. The
  double and matrix searches previously exhausted the search loop.
- **histogram-007**. For nine bins over 0 through 7 the predecessor
  of the padded upper bound can scale to exactly nine. Check both
  insertion into the last slot and direct lookup.

All 22 focused runs had the expected results across three unchanged
builds, seven isolated fixes and the combined candidate in both
expectation modes. The seven standalone Java examples changed as
described. The checks also cover a triangular distance matrix, peak
selection, NaN omission, formatting and the cumulative fraction of
the full input including samples outside the requested range.
The text labels follow stored lower edges despite a comment referring
to upper edges. Changing the rendering is outside these proposals.
Extreme underflow, overflow, reversed intervals and arbitrary gaps
in externally supplied bins remain outside these checks.
