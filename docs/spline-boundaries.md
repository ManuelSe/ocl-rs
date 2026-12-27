# Smoothing spline endpoint and residual checks

`SplineBoundaryTest` covers the standalone mathematical interpolator.
The repository records Java observations with `PIN=true`. Two isolated
proposals were checked against `8b796f0e`, 2026.12.2 and `4a80692d`.
The endpoint proposal includes a public API compatibility decision
that requires maintainer review.

## interaction-006 · Right endpoint

The upstream class describes a squared-error and squared-curvature
objective. It refers to cubic interpolation at zero smoothing but
does not explicitly name an endpoint convention. The following local
source evidence supports natural endpoints.

- In `interpolate`, the diagonal geometry and data differences are
  initialized only at indices 1 through n−2. The half-curvature at the
  left end is zero. The right half-curvature is initialized to zero.
- `quincunx` solves indices 1 through its argument minus one. Passing
  n adds an equation at n−1, where the geometric diagonal and data
  difference were never populated. The right half-curvature is then
  unconstrained by the intended endpoint value.
- For symmetric input, the extra equation can increase both components
  of the stated criterion relative to the natural solution. This is
  independent of their positive relative weighting.

### Three observations by hand

At x = (0, 1, 2), y = (0, 1, 0), use unit sigma and λ = 0.005. Let q
be half the second derivative at 1 and e the corresponding value at 2.
The left half-curvature is zero. The interior second difference is −6.
The three-point difference stencil (3, −6, 3) has squared norm 54.
Under the class's λ scaling the natural equation is

```text
(4 + 54λ) q = −6
e = 0
```

The parent solves the larger system

```text
(4 + 54λ) q + (1 − 18λ) e = −6
(1 − 18λ) q +       9λ  e =  0
```

The two fitted outer values equal −3λq. The center equals
1 + 6λq − 3λe. These give the following checks without using the
interpolator to supply an expectation.

| Quantity | Parent system | Interior system |
| --- | ---: | ---: |
| Peak at 1 | 1.141521 | 0.957845 |
| Second derivative at 2 | −17.171161 | 0 |
| Sum of three squared errors | 0.020109 | 0.002666 |
| Sum of squared second derivatives at knots | 295.569789 | 7.897811 |

For four equal-spaced samples (0, 1, 1, 0) the two interior
half-curvatures are equal. The common row sum is 5 + 18λ and the
right-hand side is −3. For the uneven three-knot fixture at (0, 1, 3)
and λ = 0 the interior half-curvature is −3/4. The tests also cover
affine inputs with unequal weights, continuity through the second
derivative, local finite differences and invalid sizes or knot order.

The correction retains the existing λ scaling. It does not establish
a new weighting model or calibrate λ. The separate `getSmoothing`
diagnostic accumulates the squares of the local cubic coefficients,
which differs from the knot curvature sum above.

### Compatibility

A direct change to the solve would affect both statistical models.
A full source search of all three trees, including tests, found
two calls in `InteractionDistanceStatistics` and one in
`StatisticalTorsionPotential`. No other direct OCL users were found.
The proposal gives `interpolate` the interior solve and adds
`interpolateWithLegacyEndpoint` for callers needing the previous
right endpoint calculation. The three chemistry calls explicitly
select that method. External callers using the old public method
can see different curves. The naming and exposure of the compatibility
method remain open to maintainer review.

For the impact study on the pin, a separate unscoped experiment changed
only the solver size. This was excluded from the draft. At least one
value changed by more than 1e−9 on every one of the 2,577 pair curves
and 7,382 torsion curves.

| Grid through | Maximum absolute value change | Maximum absolute slope change |
| --- | ---: | ---: |
| 5.8 Å | 16.704602 | 10.175836 |
| 6.0 Å | 16.704602 | 21.448389 |
| 180° | 0 | 0 |
| 330° | 0.007408 | 0.002505 |
| 357.5° | 5.469789 | 6.896412 |
| 360° | 35.316600 | 22.616202 |

The scoped proposal preserved **all 1,227,587 sampled values and
slopes per build**. The comparison traversed sorted pair keys from
the [interaction table](interaction-statistics.md) at 0.1 Å steps
from 0 to 6 and the COD torsion IDs in file order at 2.5° steps
from 0 to 360. It therefore checks both ends of every cubic segment,
midpoints and extrapolation. Each row began with `pair` or `torsion`
immediately followed by the key or ID. Values and slopes followed
in alternating order separated by single spaces, using Java's
round-trip double text and LF endings. The parent, each isolated fix
and both together produced the same SHA-256 on all three builds,
`33bd7f55f4877258e5bee4c944d18770b2d25b7dcedfacea482a4732a3aacf13`.
The [existing torsion seam](torsion-seams.md) remains unchanged.
No periodic boundary condition or new potential was introduced.

## interaction-007 · Final residual

The parent accumulates one error per polynomial segment. An n-knot
spline has n−1 segments. The final observed value consequently makes
no contribution. The independent check evaluates the returned curve
at every input, divides the difference by its positive sigma and sums
the squared errors. With the same three samples and λ = 0.1 the
reported and independently summed values are 0.095898 and 0.138814.
With the endpoint fix alone they are 0.183341 and 0.220009.

The residual proposal adds the final term when λ is nonzero and the
last sigma is positive. An exact zero diagnostic is retained for
unsmoothed interpolation, avoiding a spurious residual from polynomial
roundoff. The coefficients are unchanged. Unit, unequal and zero
final weights and a second fit on the same instance are checked.

## Verification

The test was compiled with `javac -proc:none`, the proposals and
standalone examples with `javac --release 8`. Running
`java -ea -jar junit.jar execute --class-path <classes:jar> --select-class SplineBoundaryTest`
passed five observations twice on the pin and once on both comparison
builds. The corrected suite failed in two methods on each parent,
one unrelated method on each isolated fix and none with both fixes.
The standalone examples matched the values above on all three builds.
All 84 earlier targeted controls passed on each scoped proposal and
the combined change. On the pin, all 97 tests passed with both spline
changes and both preceding interaction-typing proposals applied.
