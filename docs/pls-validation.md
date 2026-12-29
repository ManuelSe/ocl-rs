# PLS predictions and validation splits

[RegressionValidationTest](../validation/java/src/test/java/RegressionValidationTest.java)
and [LatentScoreTest](../validation/java/src/test/java/LatentScoreTest.java)
use the Java pin 8b796f0e. The independent references are analytical
linear relations. No experimental measurements or model files are used.

## Validation path · pls-001

For eight distinct rows, a holdout of k rows must leave the other 8−k
for training. The shuffled indices on the pin start at zero for both
slices. Every split shares min(k,8−k) records and omits the same number
of records. Check sizes one through seven with sixteen draws per size.
Inputs and responses must still refer to the same records.

For y = b + 2x, fit x = 1 through 4 and predict x = 5 and 6. At b = 5
the predictions are 15 and 17. The pin reports mean absolute error 5
for these exact predictions with centering enabled. Training means were
computed on the already centered data. The corrected proposal uses the
same prediction routine for scoring. Repeat with b = −11 and zero, raw
and centered fits, and a two-unit perturbation to the second response.
Check both absolute and squared error. The tolerance of 1e−12 covers
rounding in this small normalized fit, with 1e−10 for the squared sum.

Use predictors x and x² for x in ±1 through ±4 and response 5 + 2x + 3x².
Any six rows determine the two slopes and intercept. All 28 held-out
pairs were tested. Each one-factor fit has error above 0.01 and the two
coefficients and the two-factor predictions agree to 1e−7. A separate
sensitivity run over 28 × 720 training permutations gave a minimum
one-factor mean absolute error of 1.1688 and a maximum absolute prediction
error below 5.2e−12 with two or fifteen requested factors. The acceptance
thresholds allow for normalization and deflation across shuffled row orders
while remaining much smaller than the one-factor difference.

The deprecated validation helper is still used by
`RegressionModelCalculatorOptimumFactors`. The factor setter was ignored
and the final fit's centering option was not passed to the validator.
The pin reports 5 for both requested counts with centering. The candidate
selects two factors and scores the held-out rows within tolerance.
This fixture distinguishes factor count and the scoring offset. It does
not independently distinguish every centering choice in the selector.
The proposal preserves the calculator's default of fifteen factors and
the parameter object's default of three. Rank-deficient fits, model
selection on noisy datasets and user-supplied folds remain open.

## Latent vectors and settings

The second fixture has centered orthogonal columns of squared lengths 4
and 16. Check the sample variances, unit norms, score orthogonality,
reconstruction of X from scores and loadings, projection through R and
recovery of slopes 2 and 3 through R times transposed Q. Exercise all
three save variants. Use absolute tolerance 1e−10 for the small matrix
products. The reported final correlations are one on this exact fit.
The parameter copy retains centering. String properties store the
factor count only. A fresh reader keeps its own centering default.
Configuration persistence policy remains a separate question.

The [parameter persistence check](regression-settings.md) also covers
this earlier string round trip. The original setting is false, while
the reference reader returns true. The correction expectation for
LatentScoreTest.settings requires false. The fresh-reader default
without the added property stays true.
