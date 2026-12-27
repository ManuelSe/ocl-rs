# Smile vector arithmetic

`ArithmeticTest` exercises `smile.math.Math` with binary-exact anchors.
The source for the affected operations is identical at the pin, release
and development revision. The checks target the bundled library itself.
No changes to specific chemistry predictions are inferred. In particular,
the separate double dot product used by Lanczos is unchanged.

| Finding | Independent expectation | Pin observation |
| --- | --- | --- |
| smilemath-001 | The sum of a singleton equals the element. Two equal values have that same mean. | Exceptions for a minimum int singleton and a pair of maximum ints respectively |
| smilemath-002 | A squared norm of (65536, −1) equals 2³² + 1. | 1 |
| smilemath-003 | The endpoints of the int range are 2³² − 1 apart. | 1 |
| smilemath-004 | Orthogonal axis vectors of lengths 3 and 4 are 5 apart. | 3 |
| smilemath-005 | Identical samples have zero variance. Two observations separated by two have sample variance two. | −8589934592 for two 65536 integers and zero for 2³⁰ and 2³⁰ + 2 as doubles |

Each proposed correction passed its own challenge in isolation. In a
second replay with all ten corrected assertions, the three upstream builds
failed exactly the five challenges. Each isolated build retained the other
four failures. All ten passed together. The control methods exercise both
integer overflow directions, the empty mean, mixed signs, unequal lengths,
equal sparse support, sample sizes and row/column agreement. All five
short examples were run on the same upstream builds, the corresponding
isolated change and the combined build.

* **Integer totals.** Products of Java's maximum array length with either
  integer endpoint fit a long. Accumulate exactly, range check only on int
  return and divide the wide total for mean. In a separate cancellation
  probe, 2²³ copies of 2³⁰, a single 1, then 2²³ copies of −2³⁰ sum to 1.
  The old double accumulator loses the unit at 2⁵³. The combined build
  retains it. This large allocation is outside routine JUnit.
* **Products and differences.** Widen before the arithmetic. Float tests
  use exact powers with products outside float range and opposite maximum
  coordinates. Float products and differences can also round differently
  on ordinary data. The vector length policy is unchanged.
* **Sparse distance.** The first unpaired entry is already held when one
  iterator ends. Account for it once before the two tails. On the corrected
  branch compare all 64 × 64 ordered support patterns with the dense path.
  Coordinate j has magnitude j + 1 with opposite signs in the two vectors.
  This assumes ordered, unique entries and omits explicit zeroes.
* **Variance.** For i existing observations and difference d between the
  next value and their mean, update sample variance as
  ((i − 1) / i) V + d (d / (i + 1)), starting at zero for a singleton.
  This follows by expanding the sum of squared deviations after the mean
  changes by d / (i + 1). Carry the mean relative to the first observation
  to preserve small offsets. The column path uses the same recurrence.
  A discarded correction that squared the translated data failed for
  opposite values of magnitude 2⁵¹¹. Their exact sample variance is 2¹⁰²³.
  Keep this as a regression on all builds. The recurrence changes rounding
  and costs more divisions. Values outside double range remain unresolved.
