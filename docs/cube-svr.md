# Radial regression on binary feature vectors

The [test](../validation/java/src/test/java/CubeSvrTest.java)
uses the public SVMRegression wrapper with explicit ε-SVR settings.
It complements the [linear](linear-svr.md) and [two-group](svr-models.md)
models. There are no sampled inputs or fitted reference coefficients.

## Independent solution

For d from one to four, train on every binary corner. Choose a
nonempty subset S of coordinates. Let s be +1 for even parity on S
and −1 otherwise. The target is 3 + 1.25 s and the ε-insensitive
width is 0.25. The kernel at unit separation is q = 1/2 or 1/4.
Set gamma to ln 2 or twice ln 2. On binary inputs the kernel is a
tensor product of two-by-two matrices with diagonal one and off-diagonal
q. The sign vector is balanced and has eigenvalue

    λ = (1 − q)^|S| (1 + q)^(d − |S|)

The signed dual coefficients a s satisfy the intercept constraint.
Dividing the minimized dual objective by the number of rows gives
λa²/2 − a for nonnegative a. The solution is a = min(C, 1/λ).
For an interior point the residual is exactly 0.25 s. At the box
limit the residual magnitude is larger and its sign still agrees
with the coefficient. These are the coordinatewise optimality
conditions for the full convex problem. They establish the solution
outside the one-dimensional restriction as well. The intercept 3
is unique for the interior fits. For the capped fits, symmetry places
it at the midpoint of the admissible interval. The solver uses that
midpoint when there are no free coefficients.

For each query combine the two possible contributions from each
coordinate. For integer x, the factor is q^(x²) ± q^((1−x)²), using
minus inside S. Multiply the factors by a and add 3. All kernel
powers come from binary exponent shifts. No exponential or OCL
kernel method is used for the expected values.

## Evidence

Use C = 1/16 and 32, row order forward and reversed, and shrinking
off and on. The 416 fits yield 4,960 training predictions plus 69,440
queries on the grid {−1,0,1,2} in every dimension. Require exact
agreement between scalar and batch output. The wrapper comparison
and parameter access checks vary gamma and nu separately.

The kernel cache stores floats. The training entries here are exact
binary fractions in float precision. The solver threshold is 1e−10.
The preselected absolute comparison budget of 1e−8 gives a factor of
100 for termination and rounding. Grid extrapolation is modest. For
one dimension outside the training interval the absolute sum of the
two interpolation weights is q + q² + q³, at most 0.875. Inside it
is one. Products of these sums never exceed one. The budget is
specific to this construction and is not a bound on general SVR.

The largest absolute error was 4.854562e−11 rounded upward. Doubling
gamma in the wrapper caused an error of 0.015625 and failed the
prediction assertion. The [diagnostic](../validation/differential/CubeReview.java)
writes a maximum error per fit as a hexadecimal double. Its output
had SHA-256 `c710f4a4538de116845c1aaf3e52ac25c2fcf410f256823ec312b09a286a317c`
on the pin, master 46b34fc3 and combined tree ee6733c6 with assertions
on and off.

```sh
javac -proc:none -d "$out" -cp "$OCL:$JUNIT" \
  validation/java/src/test/java/CubeSvrTest.java validation/differential/CubeReview.java
java -ea -cp "$out:$OCL:$JUNIT" CubeReview | sha256sum
java -da -cp "$out:$OCL:$JUNIT" CubeReview | sha256sum
```
