# Gaussian and finite mixture distributions

[GaussianLawTest](../validation/java/src/test/java/GaussianLawTest.java) and
[MixtureLawTest](../validation/java/src/test/java/MixtureLawTest.java) exercise the
bundled Smile implementation through concrete and inherited APIs. The comparison
covers the OCL copy only. Matrix.randn uses the explicit Gaussian parameters.
No in-tree production caller of the data fit or Mixture was identified. The [sampling
follow-up](mixture-draw.md) checks exact probabilities on a finite grid.
Malformed weights and nonfinite parameters remain outside scope.

## Independent controls

At location 3 and scales ¼, 1 and 4 the normal density transforms inversely
with scale, variance quadratically and entropy additively by ln(scale) in nats.
The CDF oracle integrates the standard density from zero by composite Simpson
quadrature. Over ±3 the fourth derivative is bounded by 56, giving a truncation
bound below 2e−14 for 8192 panels. The 2e−13 budget includes summation error.
Inverse checks allow 1e−11 standard deviations for loss of precision in the tails.
A weighted fit of 0, 4 and 100 with weights ¼, ¾ and 0 has mean and variance 3.
Halving every weight halves the component weight and preserves the fitted law.

Equal unit Gaussians at ±2 have zero mean and second moment 1 + 4 = 5.
Integrating the density and its product with x² over ±12 with step 1/1024
reaches ten standard deviations past each peak. Budgets of 1e−11 for mass and
1e−9 for the moment allow for summation and the x² multiplier. The ordinary
quantile search uses an interval width of 1e−6. A peak density below 0.4
bounds the corresponding probability error by 4e−7 before rounding.

## Pinned discrepancies under review

- **smilegauss-001**. The data constructor documents maximum likelihood.
  Alternating 1 and 3 gives a likelihood optimum at mean 2 and scale 1,
  also returned by the equal-weight M step. The constructor uses the sample
  deviation √(n/(n−1)) for lengths 2, 4 and 8. A proposed local correction
  preserves rejection of fewer than two values and leaves the general sample
  deviation utility alone. Callers relying on Bessel correction would see a
  change. At zero spread the pinned median falls below the support point.
  At scales 10⁻²⁰⁰ and 10²⁰⁰ the pinned log density one standard deviation from
  zero is NaN, although −½ − ln(√(2π)) − ln(scale) is finite.
- **smilemixture-001**. The pinned variance above is 0.5. The unequal-weight
  case gives 0.8125 against 4.75 by total variance. Reversing components,
  changing units, translating and splitting components check the same law.
  At 50 the symmetric density rounds to zero. The log density is
  −48²/2 − ln(√(2π)) − ln(2) to double precision since the other term is
  smaller by exp(−200). A single observation removes the BIC penalty. Its
  pinned score is zero because the observation is skipped. Correcting this
  can affect model rankings. Near ±10¹⁰ and 10¹² adjacent doubles exceed the
  search tolerance. A 200-call CDF guard catches repeated bisection steps
  safely for nine quartiles. The proposed stopping rule reaches the analytic
  targets within two units in the last place.

## Focused verification

JUnit Console with both classes selected passed 8/8 twice on 8b796f0e,
and 8/8 each on 2026.12.2, comparison parent 4a80692d and the union25
proposal baseline. The PIN branches retain observed discrepancies separately
from corrected expectations. Each corrected suite failed only its designated
method on the pin, parent and union25, then passed with its isolated patch
and both patches together. Combined verification including MatrixElementTest
and MatrixProductTest passed 22/22. Eight deliberately incorrect controls
all failed. Both Java examples reproduced the changes. A separate 975-case
comparison preserved ordinary densities, CDFs, quantiles, log densities and
BIC scores on the pin and union25. The comparison excludes changed moments,
data fits and extreme scales. These checks leave scientific review pending.

An additional compatibility probe used two equally weighted custom
distributions returning positive infinity for log density. The unchanged
parent, individual fix and combined tree returned positive infinity.
The special case avoids subtracting two infinities in the fallback.
This does not assert that the bundled Gaussian has such a singularity.
