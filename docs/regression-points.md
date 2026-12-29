# Linear regression point diagnostics

[StraightLineTest](../validation/java/src/test/java/StraightLineTest.java)
checks the simple regression in the pinned code 8b796f0e. This is a
different implementation from [PLS](pls-validation.md). The fragment
complexity callers in SummaryFragments and ObjectiveExhaustiveStatistics
use the slope. No downstream chemistry change has been demonstrated.

## linear-002

At three equidistant x values, add the residuals (s, −2s, s) to y = 2x − 3.
Their sum and dot product with x both vanish. The least-squares line is
therefore unchanged. Use three shifts, five scales and both orders, all
exact in binary64. Compare the vector mean to the two scalar means.
Compare both the direct and cached residual vectors to the subtraction
of the fitted value from the observation.

The pin adds 0.5 to both mean coordinates and converts each residual
to an integer before storing it in a double. An observed −3.5 at x = 0
therefore gets residual 0 in place of −0.5. The proposed change removes
both adjustments. Slope, intercept and prediction remain unchanged.

The controls check integer, double and point inputs, translation of the
source integer point, coordinate arrays, setting a slope and fitting a
new line after clear. No contract for stale diagnostics between clear
and refitting or for a constant predictor is assumed.
