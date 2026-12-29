# Sampling, frequency estimates and stationary points

These tests target Smile's public numerical APIs in Java. The pin observations
use `PIN = true`. Three independent proposed corrections remain under review.

## Sampling contracts

[SamplingContractsTest](../validation/java/src/test/java/SamplingContractsTest.java)
uses reseeding on dedicated threads to isolate Smile's thread-local state.
Each permutation must contain every source index exactly once. Replaying it
with integer, float, double and object payloads must preserve the mapping,
including duplicate values and reference identities. The indexed overloads
support the row shuffling used during neural network learning and regression
tree construction. All six arrangements of three rows occur across the
100 fixed seeds. This records observed coverage only.

Scalar, batch and bounded draws are checked for interval membership,
repeatability and agreement after affine rescaling. Distribution controls
check column-major filling of two 3 × 5 matrices and the transformation from
a standard normal to mean −2 and standard deviation 4. The inverse sampler
is checked against its input quantile through the CDF, allowing 5e−9 for
the rational approximation. The generator checks address public API
consistency only.

[WeightedSampleTest](../validation/java/src/test/java/WeightedSampleTest.java)
covers both weighted overloads. Their documentation allows nonnegative,
nonzero weight vectors of arbitrary total mass. With only one positive
entry its index is certain, regardless of seed. The pin returns the
impossible index zero in 13 of 32 draws for seed 23 and weights (0, 0.125).

**smileweights-001.** Normalize the weights before building the alias table.
When the finite inputs overflow on summation, first divide by their maximum.
This changes results with unnormalized weights. The tests use exactly
representable ratios to compare fixed-seed replays after scaling. They
impose no sequence requirement across arbitrary rounding differences.

## Simple Good–Turing

[FrequencyMassTest](../validation/java/src/test/java/FrequencyMassTest.java)
uses the singleton fraction for unseen mass and sums the observed estimates
with their species counts. For log-density slope −1 the adjusted frequency
(r + 1) Z(r + 1) / Z(r) equals r. Three tables cover contiguous frequencies,
gaps and a zero singleton count. At frequencies (1, 3, 9) the neighbor spacing
gives densities (18, 6, 2). At (2, 4, 8) it gives (4, 2, 1).

For frequencies (1, 2, 4) and counts (4000, 1, 2500), the first empirical
count 2/4000 differs from the fitted one by more than the confidence bound.
The gap at 3 forces smoothing. Equally spaced log frequencies give slope
log(1250/4000)/log(4). The checks allow 2e−14 relative error for small
power-law estimates and 3e−15 absolute error for total probability.

**goodturing-001.** At frequencies 1 through 4 and counts 600, 300, 200
and 150 million, each row represents 600 million observations. The singleton
fraction must be 1/4. The signed integer total wraps before division.
A second table with counts 2 billion and 1.1 billion tests overflow of the
empirical numerator. With slope b = log(0.55)/log(2), its two adjusted
counts are 2 × 2ᵇ and 3 × 1.5ᵇ. A maximum integer frequency checks the
extrapolated endpoint and successor. Wider intermediates preserve the model.
Totals beyond exact double precision may be rounded. A single occupied bin
cannot identify the regression slope and was excluded.

## BFGS and limited-memory BFGS

[StationaryPointTest](../validation/java/src/test/java/StationaryPointTest.java)
uses offsets a = x₀ − 1 and b = x₁ + 2. Both objectives are bounded below
by 5 and attain it only at (1, −2). For the coupled objective the excess
is a² + (a + 2b)². A coordinate tolerance of 1e−8 accounts for the scaled
gradient stopping test at 1e−9 and the smallest Hessian eigenvalue above
one. The second excess (a² + b²)/2 reaches zero in a single unit step.

**smileminimum-001.** At the initial minimum the first line search rejects
a zero slope. The same exception occurs at zero tolerance after reaching
the exact solution. Accept an exact zero gradient at a finite objective,
preserving the ordinary thresholds. First-order stationarity alone cannot
exclude a saddle. These methods are separate from the OCL implementations
in force-007 and force-012.

## Verification

JUnit Console passed 10/10 twice on 8b796f0e and 10/10 each on 2026.12.2,
4a80692d and union38. Corrected expectations failed only scaled, largeCounts
and exact before correction. Each isolated Java 8 patch passed 2/2.
Combined verification with RankStatisticsTest and BasisWidthTest passed
20/20. All ten deliberately wrong assertions failed. Three Java examples
reproduced on the pin, parent and union38 and passed with isolated and
combined patches. Applying the three patches in all six orders produced
identical source for each of the two bases, parent and union38.

A separate sweep used Java Random(324). For each trial 0 through 999, three
counts were drawn uniformly from 1 through 1000 for frequencies 1, 2 and 3.
Their large counterparts used a factor of 1,500,000. A fourth draw a from
1 through 255 defined weights (0, a, 0, 256 − a). The trial number seeded
64 draws from these weights divided by 256 and again from the weights
scaled by 2 raised to (trial modulo 17) − 8.

The original builds missed the singleton fraction or probability checks in
924 large tables. Scaled draws differed in 907 trials. Neither discrepancy
remained after correction. Small-table estimates and normalized draws stayed
identical across the original and corrected builds.
