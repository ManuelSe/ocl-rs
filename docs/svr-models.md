# Support vector regression models

[SvrModelTest](../validation/java/src/test/java/SvrModelTest.java) exercises
both bundled libsvm 3.23 solvers. SVMRegression calls the copy with progress
support in com.actelion.research.calc.regression.svm. Both solvers use
org.machinelearning.svm.libsvm model, parameter, problem and node objects.

## Independent model checks

- For linear ν-SVR with x = ±1 and y = 3 + 2x, opposite coefficients of
  magnitude a give dual objective 2a² − 4a with 0 ≤ a ≤ Cν. Thus
  a = min(1, Cν). Both copies are checked at five ν values with C = 2,
  nine queries each, including support counts and one-based indices.
- Five identical inputs with labels −2…2 permit leave-one-out validation
  independent of shuffle order. At zero loss width, any median of the
  remaining four labels minimizes absolute loss. The midpoint convention
  gives (0.5, 0.5, 0, −0.5, −0.5). The absolute errors sum to 8, yielding
  Laplace scale 1.6. The regression probability API leaves a class probability
  buffer alone. No classification fit is required.
- A two-row identity Gram matrix with labels ±2 and loss width 0.5 yields
  coefficients ±1.5. A query with similarities (t, 1−t) must give
  1.5(1−2t). The text format stores kernel row IDs, omits training indices
  and preserves predictions across the two readers. Buffer and file readers
  and a Java object round trip are exercised.
- Handwritten sparse models use coordinates 1, 3 and 7 and a query with an
  extra coordinate 9. Direct dot products and squared distances determine
  linear, cubic, sigmoid and radial kernel outputs. The tolerance of 2e−15
  allows for the different power evaluation order. Exact binary fractions
  are required in the linear and precomputed cases.

## Automatic selection under review

[AnalyticalSvrTest](../validation/java/src/test/java/AnalyticalSvrTest.java)
checks zero-based matrix conversion, explicit fitting, progress callbacks,
cancellation, retry and automatic settings. The [paper cited in the
estimator](https://doi.org/10.1016/S0893-6080(03)00169-2) targets the
insensitive zone. Both bundled solvers use `p` for that width and `eps` for
termination, consistent with the [libsvm 3.23 options](https://github.com/cjlin1/libsvm/blob/v323/README#L144-L146).

For **analyticalsvr-001**, two orthogonal unit descriptors each have three
replicates at responses m−s, m, m+s with m = 2 or 10. Within each group the
three nearest neighbours have equal weights. Their residual sum of squares
over both groups is 4s². Four residual degrees of freedom give variance s²,
equivalently (3/2) × 4s²/6. The automatic width should be
p = 3s√(ln(6)/6). The pin truncates 3/2 to 1 and assigns the resulting width
to the solver tolerance. At s = 0 the tolerance fails parameter validation.
The test stops before invoking the solver in that invalid case.

The proposal sets `p` to the estimated width and uses the standard 0.001
tolerance, also used in the helper's ν-SVR and earlier epsilon-SVR settings.
Explicit settings remain unchanged. The two descriptors have kernel
similarity exp(−1) at gamma 0.5. The closest zero-loss predictions are
2−s+p and 10+s−p. The dual coefficient required to support them is half the
gap divided by 1−exp(−1), below C in all three cases. They therefore achieve
the optimum. The 2e−7 fit budget covers the single-precision kernel cache
for this two-point problem. Parameter comparisons allow at most 1e−13 for
the means, roots and logarithm.

| Spread | Pinned fit | Proposed fit |
| ---: | --- | --- |
| 0 | Invalid tolerance | 2, 10 |
| 1 | 1.6, 10.4 | 2.639402, 9.360598 |
| 2 | 1.1, 10.9 | 3.278804, 8.721196 |

The pin column records observations only. Retraining with automatic selection
can materially change results. No change is proposed for manually supplied
parameters, stored models, the sample cutoff or degenerate all-zero targets.

## Focused verification

JUnit Console passed 8/8 twice on 8b796f0e and 8/8 each on 2026.12.2,
4a80692d and union27. The corrected suite failed only tubeSettings on the
pin, parent and union27. The isolated Java 8 correction passed 3/3 and the
combined overlay passed 17/17 including LinearSvmTest and the corrected
RegressionSettingsTest. Eight negative controls were rejected. The Java
example reproduced on unchanged and corrected builds.

A separate check used Java Random(127) to populate 16 matrices of 12 × 4
uniform values with response 2x₀ + cos(x₁) − x₃. Linear and radial kernels,
widths 0, 0.1 and 0.5, gamma 0.25, C = 2 and tolerance 0.001 gave 96
explicit fits. All predictions were identical on refitting and across
the pin and combined correction.
