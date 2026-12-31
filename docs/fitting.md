# Straight-line weights and fitted parameter order

[Reproducible observations](../reports/fitting.json) · [Earlier SVD work](svd-panel.md)

The fitting methods of `com.actelion.research.util.NumericalRecipes`
have no other callers in the main source tree examined. Both methods
are public. Their contracts are in the implementation comments.
The data are indexed from zero in Java. Results from `fit` are private
and are read by reflection for testing. No accessor is proposed.

## numerical-002 · S1-A

When `mwt` is zero, measurement uncertainties are unavailable.
The call fails with a null array and the computed slope depends on
the supplied values with a populated array. The condition for
scaling the deviations from the mean is reversed. A weighted fit
therefore mixes a weighted mean and unweighted deviations.

For x = (0, 1, 2, 3) and y = (1, 3, 5, 8) solve the two normal
equations directly. Equal weights give intercept 4/5, slope 23/10,
residual sum of squares 3/10 and residual variance 3/20. The diagonal
of the inverse normal matrix is (7/10, 1/5). Multiply by the residual
variance only for unweighted data. For standard deviations (1, 1, 1, 2)
the respective weighted results are 17/19, 41/19, 3/19 and inverse
diagonal (29/38, 13/38). With two residual degrees of freedom the
upper tail is exp(−χ²/2). OCL defines q = 1 in unweighted mode.

The pin gives slopes about 0.755 and 3.173 for the latter uncertainty
array in unweighted and weighted modes. All six fields agree for
unit sigmas. Of 243 cases with modes 0, 1 and −1 and four standard
deviations independently chosen from 1, 2, 3, only the three unit
controls pass before correction. Multiplying all sigmas by two
preserves both weighted coefficients, doubles their uncertainties
and divides the weighted residual sum by four.

## numerical-003 · S2-A

Initialize `FittingFunction.alamda` to a negative value, iterate
`mrqmin`, then use zero for covariance output on the same solver.
For the built-in line, the first parameter is the slope. Holding it
fixed at 2 for y = 2x + 1, four independent unit errors imply an
intercept variance of 1/4 and a slope variance of zero. These entries
are returned in reverse order. A swap of local double values cannot
change the caller's array. Passing array references and positions
restores the order without changing the compressed working curvature
matrix. The final curvature layout is outside these checks.

For y = 1 + 2x + 3x² + 4x³ at integer x from −2 to 2, exercise
24 parameter orders, 15 nonempty masks and two uncertainty vectors,
(1, 1, 1, 1, 1) and (1, 2, 1, 2, 3). Start free coefficients at zero
and fix the others to their generating values. Invert the free
normal matrix by rational cofactors, embed it in the original
positions and require zeros elsewhere. All 720 fits recover the
coefficients. Only the 192 leading-block masks give the correct
covariance before the fix. The other 528 pass after correction.

The same private swap helper is used for pivot exchanges. As an
additional implementation check, the private elimination routine
was exercised on all 2,112 invertible two by two integer matrices
with entries in [−3, 3]. Direct inverses and two known solution
columns agreed within 1e−12 on the isolated mask patch, pool and
combined build in both assertion modes. These artificial matrices
do not establish a separate public pivot defect.

## Scope and repeatability

The two isolated changes independently clear their own cases and
preserve the other failure counts. All 963 cases pass together.
The maximum pooled covariance error is below 7e−15. The bound for q
is 3e−7 from the gamma routine stopping threshold. Other line fields,
coefficients and covariance use 1e−12 absolute tolerance. Squared
residuals for exact cubics must be below 1e−23. Singular designs,
invalid standard deviations and convergence of nonlinear fits remain
outside this panel.

The pin, draft parent 4a80692d, master 46b34fc3 and previous combined
tree 098ae4f9 agree byte for byte. The pool af552767d includes
numerical-001, 7b5e9f252 and 6c673a132. Its observations equal the new
combined tree dd248b9c. The three Java examples and paired JUnit
controls were also exercised against the unchanged release, parent,
individual fixes and pool. No release baseline was replaced.

Compile and run with the eight indicated jars in Bash. Use a fresh
local folder and keep the observation files there.

```bash
javac -proc:none -cp "$pin" -d "$work" validation/differential/{FitPanel,Pivots}.java
for build in pin current26 master numerical-002 numerical-003 group union77 union78
do
  jar=${builds[$build]}
  for flag in ea da
  do
    java -"$flag" -cp "$work:$jar" FitPanel >"$work/$build-$flag.panel"
    case "$build" in
      numerical-003|group|union78) java -"$flag" -cp "$work:$jar" Pivots ;;
    esac
  done
done
python3 scripts/fit_panel.py "$work" | cmp - reports/fitting.json
```

Here `builds` is a Bash associative array of local jar paths.

## Display and listener contracts

RegressionDisplayTest also checks six public display methods and
DataProcessor progress listeners. For the exact binary value 1/16,
the Gaussian parameter uses US half-up rounding (0.063) and the
power parameter uses half-even rounding with the format locale
(0.062 or 0,062). Changing the locale and restoring it leaves both
stored values intact. The activation label Tangens and the spelling
ParameterRNDForest are preserved. These strings are display output.
They are unsuitable as portable parameter serialization.

Registering listeners A, B, A delivers start events in that order.
Removing A once leaves B, A for the update. Removing B delivers
stop only to A. Removing the last listener suppresses further
callbacks. A thread master can request cancellation independently.
The three tests passed with assertions on and off in fresh JVMs on
the pin, master and the combined build.
