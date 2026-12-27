# Scalar roots and tridiagonal solves

`SolverTest` uses explicit functions with independently known roots.
The checks apply directly to the bundled Smile routines.

**smileroot-001**. For a translated cubic the initial midpoint can be an
exact root with zero derivative. The safeguarded Newton routine takes
a zero-over-zero step and returns NaN. Five centered cubics check the
initial sample. The polynomial x³(2x² − 6x + 5) at x = 1 has value and
derivative one. A full step therefore lands exactly on zero. The
correction recognizes a zero before either derivative evaluation.
For x³ − 1 at x = 0 only the derivative is zero. Bisection remains
necessary and finds one. Both endpoints are exercised too.

**smileroot-002**. Brent's implementation repeatedly halves the
previous threshold, including its floating point adjustment. For
(x − ¼)³ on [0,1] with requested accuracy 0.01, the reported half-width
after 30 steps is already below 0.0008. The method still consumes
40 iterations and reports exhaustion. The test tracks an independent
bracket from the signs of all samples. Both returned estimates meet
the requested tolerance. The correction bases each threshold on the
original argument. The example stops after 18 iterations. Check 31
additional interior roots at tolerance 1e-4 and require convergence
before the limit. Controls exercise positive and negative square roots,
endpoints, invalid tolerances, brackets and iteration counts.

Both example programs were run on the pin, release, development snapshot,
their own correction and the combined build. Each isolated correction
resolved its own failure. The combination passed all five methods.

For dimensions 1 through 32, construct the right hand side from a
periodic integer solution and the tridiagonal coefficients (−1,5,2).
NaN sentinels check that unused endpoints are ignored. Strict diagonal
dominance limits error amplification. The 1e-14 absolute bound allows
roundoff during forward elimination and back substitution on values of
magnitude at most two. Check right hand side preservation, a zero first
pivot and a later zero pivot.
