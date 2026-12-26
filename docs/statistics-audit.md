# Numerical columns, correlations and binary classification

Run `python3 scripts/project.py test-java` after setup. The three classes
below have identical sources on the validation pin `8b796f0e` and the
comparison build `4a80692d`. No molecular input or external data is used.
The tests keep the pin's observed failures separate from the proposed
contracts. A passing observation does not accept a discrepancy.

## CorrelationCalculator

[CorrelationAuditTest](../validation/java/src/test/java/CorrelationAuditTest.java)
enumerates all 65,536 pairs of four-row columns over −2, 0, 3 and NaN.
For each pair, discard rows with a missing value on either side. Check
the retained count and both Pearson and Spearman coefficients. For
Spearman, twice the midrank is one plus twice the number of smaller
values plus the number of equal values, including the current value.
This handles ties without sorting. For each coefficient, sum products
of differences over unordered row pairs and divide by the geometric
mean of the two sums of squared differences. Each sum carries the same
factor of n relative to its centered equivalent. Zero variance and
insufficient data give NaN. The independent sums are small integers.
The absolute bound of 2e−15 allows for rounding in the centered means,
products and final normalization on this bounded domain.

Rank preservation under a monotone transform, reflection, signed zero
ties, triangular matrices, empty matrices and repeated calls are checked
separately. The matrix method reuses the scalar calculator. Callers such
as `MatrixFunctions.getCorrSpearman` use the coefficient, which stays NaN
for invalid pairs. No change in a fitted model is inferred.

**correlation-001**. After comparing two three-row columns, a third
column with two rows gets counts [3, 3] despite neither comparison being
performed. `getValueCount()` documents the number of values used. Reset
it on entry and count complete Spearman rows before the minimum-length
check. Then the matrix row is [0, 0], and a single valid Spearman pair
is counted as one as in Pearson. A missing singleton counts as zero.
This requires reading the singleton row even when the coefficient is
undefined. No rank or coefficient formula changes.

## DoubleArray

[DoubleArrayAuditTest](../validation/java/src/test/java/DoubleArrayAuditTest.java)
checks the numerical column used by the correlation callers. It spans
32 initial capacities with 256 values each, insertion indices, scalar
and bulk overloads, empty input, clearing, construction, aliasing and
formatting. For 96 descending sequences of length n with offset k,
use n(n+1)/2 and n(n+1)(2n+1)/6, adding nk to the sum and
kn(n+1)+nk² to the sum of squares. The RMS here is about zero. The
mean and median equal (n+1)/2 + k. For 1, 8, 64 the geometric mean is
8 with an absolute allowance of 2e−15 for the fractional power. Empty
sentinels describe Java behavior only.

| Finding | Observation and independent check | Isolated change |
| --- | --- | --- |
| doublearray-001 | Nonempty integer arrays throw ArrayStoreException. The IntArray path already converts values, and every int fits exactly in binary64. | Widen individual elements, including both integer limits. Retain copying and rejection of zero capacity. |
| doublearray-002 | After get() or median(), inserting another value writes past the trimmed buffer. Copying from a double array or collection can leave the same state. | Reserve space before writing when full. Preserve the normal growth path and earlier returned arrays. |
| doublearray-003 | toList() includes spare slots and even cleared entries. Its length should equal size(). | Copy only the live prefix to a detached mutable list. Leave the backing array alone. |
| doublearray-004 | With spare capacity, self-append reads newly appended values because the loop bound grows each time. A guarded getter halts on the first extra read. | Save the initial source size. Appending [5, 7] to itself once yields [5, 7, 5, 7] and returns index 3, as with a separate source. A full destination also needs doublearray-002. |

## PrecisionAndRecall

[ClassificationAuditTest](../validation/java/src/test/java/ClassificationAuditTest.java)
covers 6,561 binary tables with each cell from 0 to 8. In TP, TN, FP,
FN order let the cells be a, b, c, d. F1 is 2a/(2a+c+d), with zero
for no true positives by convention. Cohen's kappa is
2(ab−cd)/((a+d)(b+d)+(a+c)(b+c)) via expected discordance. Undefined
kappa and empty accuracy are checked as NaN. Absolute allowances of
2e−16 for accuracy, 5e−16 for F1 and 3e−15 for kappa account for the
complement, harmonic mean and chance correction respectively. These
bounds concern small tables only. Transposition exchanges recall and
precision while preserving F1 and kappa. Macro and pooled results are
distinguished. Parsing, malformed tags, public counters, setters,
addition, aliasing and text output are covered. The demo main is outside
scope.

## Verification

JUnit with assertions enabled passed 16/16 twice on the pin and once
on the comparison build. A temporary recall denominator mutation
substituting FP for FN failed both the exhaustive and pooled checks.
The 12 classification and array tests also passed under a German locale.

For local correction trials, compile the tests with both PIN constants
set to false in temporary copies. On each build the five witnesses
failed before patching and the other eleven passed. Each proposed
change compiled with `javac --release 8` and passed its own witness and
control when loaded ahead of the jar. All 16 passed together with the
five corrections combined. Each draft's fenced example was run before
and after its isolated correction on both builds. The trials do not
establish behavior under concurrent mutation, overflow, unbounded
floating inputs or downstream model training. Independent review remains
open.

## Independent follow-up

On both Java revisions a second check used `Random(456)` for 20,000
column pairs of lengths 0–36 with ties, nonfinite values, signed zeros
and mismatched lengths. Across both methods 4,274 counts were incorrect
before the change and none after it. All 40,000 coefficient comparisons
agreed under `Double.doubleToLongBits`, which canonicalizes NaNs. A
separate check covered 256 sizes after trimming, clearing and self-append.
Self-append from a full backing array requires both doublearray-002
and doublearray-004. Each individual change has a separate reproducer.
