# Numerical storage and filtering

## Storage and conversion

[NumericalStorageTest](../validation/java/src/test/java/NumericalStorageTest.java)
uses a custom numeric Smile attribute to store concentrations in nM and render
them in µM. The conversion factor is part of the fixture. The public base
constructors supply names, descriptions and optional weights. Attribute
equality and hashing omit weight. All three row constructors are exercised
with a missing response and two weighted or unweighted records.
The known responses at 125, 250 and 500 nM are 7, 5 and 1, exactly on the line
y = 9 − 2x/125. The numerical column adapter and Pearson calculator must
recover three pairs with coefficient −1. Datum weights are checked separately.

A dense six-slot vector records each sparse edit independently. Ten cyclic
rotations of ten edits check insertion return values, iteration order,
replacement, removal, signed zero and the dot product x₀ − 2x₂ + 3x₅.
The reference vector is appended in increasing index order as required by
the merge traversal. Arbitrary append order was outside the test.

For the integer logarithm used to size count fields, exact powers of two
and adjacent integers establish each floor transition up to the signed
32-bit limit. The change-of-base examples and the Pearson coefficient
allow 1e−14 absolute rounding error on values of magnitude at most 30.
The other numerical assertions use exact dyadic or integer inputs.

The histogram reads a bracketed array and puts 0 and 0.5 in the first
bin and 1, 1.5 and 2 in the second. Formatting hides the small extension
of the final bin. The pattern with optional leading digits prints zero
as `.00` at two digits. Replacement and append are checked against
the separately inspected text in a temporary file.

## Double filtering discrepancy

[SlidingFilterTest](../validation/java/src/test/java/SlidingFilterTest.java)
checks the zero-padded sum using an identity kernel, impulses, edge values,
a signed derivative, short signals and even-width rejection. The pin adds
half a unit for every coefficient, including those multiplying padded zeros.
A unit kernel changes 0 to 0.5. A three-tap blur changes a zero signal to
a constant 1.5.

**slidingwindow-001 (S1-A, pending review).** Upstream commit 50fb23556
introduced the offset in the double overload when adjusting border handling.
The proposed one-line correction restores the earlier weighted sum while
keeping the current padding. No production caller of this generic double
overload was found in the pin. Flexophore uses a separate class,
SlidingWindowDistHist, covered by the earlier window-001.

The integer example in SlidingWindow uses nonnegative histogram values.
The integral overloads cast each term after adding 0.5. A value of −2
with a unit coefficient thus becomes −1. Negative half ties, signed limits
and per-term rounding of fractional kernels are recorded as observations.
Signed rounding intent is unspecified and the candidate leaves both integral
paths unchanged.

An independent sweep distributed each input at index k to output
k + floor(width/2) − j with weight j, skipping destinations outside the
array. The five kernels were [1], [0.5], [0.25,0.5,0.25], [−0.5,0,0.5]
and [0,0,1,0,0]. All 625 length-four signals over integers −2 through 2
were tested with each. All 3,125 double arrays disagreed on the pin, parent
and combined baseline. All matched on the isolated and combined corrections.
The corresponding integer and byte arrays were identical across all runs.

## Focused verification

JUnit Console with assertions enabled and
`execute --select-class NumericalStorageTest --select-class SlidingFilterTest`
passed 8/8 twice on 8b796f0e and once each on 2026.12.2, 4a80692d and the
combined baseline at 80ffdd15f. Perturbed expectations failed 8/8 on the
pin. The direct API scan found 55 signatures, 28 additional relative to
the inventory used for this pass.

The corrected floating-signal expectation failed on the pin, parent and
combined baseline. The patch passed `git apply --check` and `javac --release 8`
on both parent and combined sources. The isolated correction passed 3/3.
Combined checks including the earlier AttributeDataTest correction passed
19/19. The draft Java example reproduced the shift on all three unchanged
builds and returned zeros on both corrected builds.
