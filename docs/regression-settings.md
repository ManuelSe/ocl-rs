# Regression settings and response units

[RegressionSettingsTest](../validation/java/src/test/java/RegressionSettingsTest.java)
checks selection and configuration of all eight regression methods. The container
defaults to PLS, caches its estimators and trims method names. The static factory
creates new instances and rejects an unknown name. The tests restore the
process-wide `smile.threads` property set by several constructors. No stochastic
forest, clustering or network training enters the comparisons.

## Independent controls

- A two-response median model has column medians 12.5 and 0, independent of
  predictor values. Reusing the container and refitting on an odd number of
  rows checks replacement of the old response.
- For linear epsilon SVR at x = ±1 and y = ±2, the minimum-norm line inside
  the tube of width parameter p = 0.5 has slope 1.5 and intercept zero.
  By symmetry zero intercept minimizes the sum of losses for fixed slope.
  Reducing the slope by δ costs 2Cδ in loss and saves at most 1.5δ in the
  quadratic penalty. With C = 10 the optimum is therefore 1.5. The prediction
  at x = 3 is 4.5. The stopping tolerance and the tube parameter are separate.
- [PowerRegressionTest](../validation/java/src/test/java/PowerRegressionTest.java)
  uses y = (x+1)ᵏ with k = 1 or 2 and λ = 1/k. The forward transform yields
  kx exactly. A single latent factor suffices. The 1e−12 absolute budget on
  these small fits allows for the normalizations and inverse power operation.
- [BoxCoxLawTest](../validation/java/src/test/java/BoxCoxLawTest.java) uses
  the explicit reciprocal and inverse-square-root forms 1−1/x and
  2(1−1/√x) on positive magnitudes. The signed extension mirrors these for
  negative inputs. A relative inverse budget of 2e−15 covers rounding in
  log, exp and power for the chosen exact squares.

## Discrepancies under review

**regparams-001**. File and string persistence lose the PLS centering flag.
The file path also loses the Box–Cox exponent and leaves a stale factor count
in the properties. A manually configured SVM restores degree −1, which triggers
automatic tuning in SVMRegression.createModel, and p = 0.1. The proposal keeps
the settings in sync. Older files cannot supply missing values. Legacy files
and strings and rejection of a mismatched PLS file were exercised. Java
serialization IDs remained unchanged for all three parameter classes.
Classification weights are outside epsilon SVR.

**pls-002**. A supplied exponent is overwritten by the model constructor.
Integer and byte prediction paths and training results expose transformed
units, even though matrix and double predictions restore the original units.
At x = 5 for k = 2 the pinned predictions are 10 and 36 respectively.
The proposed fix also affects callers applying a manual inverse to training
results. Model scoring in the earlier pls-001 proposal remains separate.

**boxcox-001**. The logarithmic inverse exponentiates zero and returns 1.
Every negative exponent selects the logarithmic branch. The proposed change
follows the signed examples in BoxCox.test01 for magnitudes above one.
Negative exponents change behavior. A finite inverse then requires transformed
magnitude below −1/λ. Both signs at unit magnitude map to zero and smaller
magnitudes can collide with larger opposite-signed values. For example, at
λ = 1 both 0.5 and −1.5 give −0.5. Zero input, signed-zero preservation and
out-of-domain predictions remain outside the inverse claim. This interpretation
of the signed range needs maintainer review.

## Verification

JUnit Console with the three classes passed 10/10 twice on 8b796f0e, then
10/10 on each of 2026.12.2, 4a80692d and the union25 proposal baseline.
The corrected expectations failed one named method per suite on the pin,
parent and baseline. Isolated Java 8 overlays passed each suite. All 13
corrected tests including RegressionValidationTest passed together on union25.
Ten deliberate changes to expected answers were rejected. All three Java
examples reproduced on the unchanged parent and passed after isolated fixes.

A separate combined check loaded legacy PLS Power settings containing only
Name and Factors into the factors-only constructor, retaining model default
0.6. An explicit zero survived both file and string storage as Lambda=0.0.
Training on x = 1…4 and y = 2ˣ returned the four responses and predicted 32
for x = 5 through byte, integer and double overloads within 1e−12.
