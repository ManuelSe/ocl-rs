# Prediction errors, scales and partial spectra

## Independent checks

[PredictionErrorTest](../validation/java/src/test/java/PredictionErrorTest.java) compares
the targets (2, 4, 6, 8) with predictions (4, 1, 8, 8). Absolute errors (2, 3, 2, 0)
give mean 7/4, median 2 and squared sum 17. Relative errors (1, 3/4, 1/3, 0)
give mean 25/48 and median 13/24. The weighted version divides each term by
log10(10 + target). This weighting and the 0.0001 denominator floor for small
targets describe the Java conventions. No general claim about the suitability
of these weights for negative responses is implied.

The centered dot product is 19 with squared lengths 20 and 34.75. The squared
Pearson coefficient is 361/695. Giving the tied predictions midrank 3.5 yields
squared Spearman coefficient 49/90. A 2e-14 absolute tolerance covers rounding
in short reductions, logarithms and square roots on this scale. Threshold 4
includes equality for each direction. The high class has observed agreement
1/2 and chance agreement 5/8, hence kappa −1/3. The low class has perfect
agreement. A second, perfect fold checks ordering and the four fields averaged
by the fold summary. A failed model has its own status and text.

[MatrixScaleTest](../validation/java/src/test/java/MatrixScaleTest.java) checks
piecewise affine maps 1−4x, 1+2x and 5−2x on a quarter-step grid from −2 to 3.
The segments agree at shared endpoints. Tests cover sorting, revalidation
and offsets on both sides of the 1e−7 adjacency tolerance. Outside the intervals
the double overload gives NaN while the float overload gives zero. These are
observations only. No documented common sentinel was found.

The storage checks distinguish a copied matrix from a shared array by mutating
each side. All four transpose flag combinations are checked against scalar
products for 12 inner lengths with incompatible shapes as controls. The small
integer inputs give exactly representable products. For the two SimPLS prediction
overloads the centered samples are (2,−2), (−1,4), (0,0). Multiplication gives
(3,−8), (0,13), (0,0) before adding the response mean (5,7).

[PartialSpectrumTest](../validation/java/src/test/java/PartialSpectrumTest.java)
uses a symmetric 2×2 block with diagonal 4 and off-diagonal 1. Its sum and
difference directions give eigenvalues 5 and 3 above a separate 2. Orthogonal
columns (3,4,0) and (0,0,2) give singular values 5 and 2, also after transposition.
The tests check unit lengths, orthogonality, Av = λv, Av = σu and Aᵀu = σv
without requiring specific signs. An absolute tolerance of 1e−10 on these
small, separated spectra allows roundoff from normalization and projection
while remaining much smaller than the unit gap. Workers seed their own Smile
thread-local stream. The optional native backend was absent.

## Two candidate corrections pending review

* **modelerror-001 (S1-A).** The minimum absolute error starts at 2³¹−1.
  A one-factor PLS model trained on y = 2x with centered inputs reproduces
  the same clipping as a direct summary. Offsets of 2³⁰, 2³¹−1, 2³¹ and 2³²
  make all residuals equal in magnitude. Initializing the minimum to positive
  infinity gives the exact answer in all four cases. This changes a reported
  statistic only. Empty or non-finite data are outside this test.
* **smilelanczos-001 (S2-A).** A nonzero start can give an exact eigenvector.
  Testing the residual for zero after normalization mistakes convergence for
  failure. The candidate checks the starting norm before normalization.
  The zero operator is still rejected. Seeds 1 and 3 fail on the pin while 2
  succeeds. A separate sweep reset the seed to each integer from 1 through
  100 immediately before requesting one eigenpair of [4], [−4], diag(1,0)
  and the symmetric control above, or one singular triple of (2,0) as a row
  or column. Each of the five non-control cases threw 86 times on the pin,
  parent and combined baseline. Both corrected builds returned the expected
  leading value in all 600 calls. Previously failing calls can now consume
  additional random numbers on restart. Requests beyond the available rank
  and general convergence remain outside this evidence.

## Verification

Compiled the three test classes against the pin and ran JUnit Console
`execute --select-class PredictionErrorTest --select-class MatrixScaleTest --select-class PartialSpectrumTest`
with assertions enabled. All 11 methods passed on 8b796f0e, 2026.12.2,
4a80692d and the combined candidate baseline at 319240f1e. All 11 failed
when expected values or seed classifications were deliberately perturbed
in temporary copies. Direct bytecode mapping found 57 signatures, including
32 additional signatures relative to the working inventory.

The two corrected expectations each failed at the named discrepancy on the
pin, parent and combined baseline. Both patches passed `git apply --check`
on parent and baseline and compiled with `javac --release 8`. Isolated
checks passed 4/4 and 3/3 respectively. Combined checks included the earlier
SingularFactorTest correction and passed 14/14. The two draft snippets
were compiled and run before and after both overlays. These are focused
checks only. The Java release gate remains separate.
