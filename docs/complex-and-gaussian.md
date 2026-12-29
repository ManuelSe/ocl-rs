# Complex values and Gaussian functions

The tests address the bundled Smile implementation. They exercise a
real-valued eigensolver that stores conjugate pairs in adjacent columns,
the normal distribution and the public radial basis fitting routines.
No prevalence estimate in molecular data is inferred. Both proposed
corrections are pending independent review. The Java tests preserve
the pin's observations with `PIN = true`.

## Independent expectations

[ComplexPlaneTest](../validation/java/src/test/java/ComplexPlaneTest.java)
uses a 7 × 7 grid of Gaussian integers. Multiplication by the conjugate
gives an independent division oracle for all 48 nonzero divisors.
Exponential and trigonometric checks use exp(log 2) = 2, sinh(log 2) = 3/4
and cosh(log 2) = 5/4. A block triangular matrix has eigenvalues 5 and
2 ± 3i. The paired real columns must satisfy Av = (2 + 3i)v as a complex
vector, regardless of its normalization. JMatrix uses its own division
routine and returns intermediate Complex values. The 5e−14 absolute
tolerance covers rounding of a short sequence of arithmetic operations on
small inputs and the 3 × 3 eigenproblem. Overflow of intermediate squares
and hyperbolic functions remains outside this range.

[GaussianIntegralTest](../validation/java/src/test/java/GaussianIntegralTest.java)
integrates the series for exp(−t²) term by term with factor 2/√π at 49
arguments in [−1.5, 1.5]. The omitted alternating tail after degree 65 is
below 2e−26. The 2e−15 direct tolerance covers rounding in the finite sum.
Inverse checks use 2e−14 to allow for the decreasing derivative, and 6e−14
after scaling by 2√2. The faster erfcc uses its stated relative tolerance
of 1.2e−7. Integration by parts bounds erfc(x) above by
U = exp(−x²)/(x√π) and below by U/(1 + 1/(2x²)) for positive x.
Five tails through 24 use these bounds. The inverse tail round trip is
a consistency check. Finite endpoint sentinels are reference observations.

[BasisWidthTest](../validation/java/src/test/java/BasisWidthTest.java)
checks the default Gaussian response and its invariance when the radius
and bandwidth scale together. The three possible centers 0, 2 and 8 give
global bandwidth 8/√6. Their mean distances to both neighbors are 5, 4 and 7.
Separate two-point clusters of radius one exercise the scale multiplier.
The discrete metric on distinct labels assigns distance two to every
unequal pair. With 30 points and two medoids every solution has loss 56,
independent of which points are chosen. Non-medoids tie with the first
center, leaving a singleton and a cluster with squared distance sum 112.
At one positive width each response is exp(−1/2), with 2e−15 tolerance
for rounding of distances, square roots and scaling.

## Findings and decisions

**smilecomplex-001.** Conjugating a real number negates its imaginary
zero. The values compare equal and hash differently, so map lookup fails.
Normalize zeros only in the hash. Preserve the phase of −1 ± 0i as ±π
and preserve the serialized signed bits. An identity check also restores
reflexivity for a NaN component. Distinct NaN objects remain unequal.

**smilebasis-001.** Four observations and two medoids round the automatic
neighbor limit to zero in CLARANS and in the three metric basis learners.
For 324 observations and 162 medoids the CLARANS default rounds to 328,
above its own limit. Keep the implemented coefficients and bound only the
inferred limits before the existing minimum-search rule. Explicit zero and
excessive budgets remain invalid.

With two repeated object references both already selected, the search
rejects every possible replacement. An explicit one-search probe using
boxed integers (0, 0, 2, 2), the discrete metric, k = 2 and budget 1 hit a
two-second process timeout on pin, parent and union35. Isolated and combined
builds both returned zero loss. The proposal stops at that optimum. This
can change the random stream available to later fits.

Zero-spread local fits can produce NaN at their own centers. Reusing the
existing half-nearest-center fallback for these cases assumes distinct
centers and is a policy choice for review. Existing positive-spread rules
are retained. Previously saved zero-width functions would need refitting.
No rule is proposed for requesting more centers than distinct values.

## Verification

JUnit Console passed 10/10 twice on 8b796f0e and 10/10 each on 2026.12.2,
4a80692d and union35. Corrected assertions failed only keys and learnedWidths
on pin, parent and union35. Isolated Java 8 patches passed 4/4 each.
Combined tests with GaussianLawTest passed 15/15. The four basis tests also
passed with 1, 2, 4 and 16 workers. All ten intentionally wrong assertions
failed. Both Java examples reproduced on pin, parent and union35 and gave
the expected output with isolated and combined corrections.

A separate single-worker sweep used Java Random(318) to draw 100 samples
of 35 values from [0, 30). Smile was seeded by sample number 0 through 99.
For three centers and unit scale, medoids, memberships, losses and basis
responses at radius one were unchanged across the three originals and
both corrected builds. Another 10,000 pairs from nextGaussian retained
the original hash for nonzero components.
