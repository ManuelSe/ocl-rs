# Matrix helpers and descriptor comparisons

[MatrixFunctionsTest](../validation/java/src/test/java/MatrixFunctionsTest.java)
covers [MatrixFunctions](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/calc/MatrixFunctions.java).
Run `python3 scripts/project.py test-java`. The calculations use small
integer inputs. No descriptor or force-field defaults are changed.

## Independent values

* Classify symmetric two-by-two matrices by the first diagonal and
  determinant. For a and c from 1 through 5 and b from −5 through 5,
  133 forms are positive definite and 128 indefinite. Reconstruct
  each positive example from the lower factor and compare its inverse
  with the adjugate divided by the determinant. Omit the 14 singular
  cases from this sweep to avoid rounding at zero. A separate all-ones
  matrix has an exactly zero second pivot. Include a pivot swap, a
  known three-by-three integer factor and a one-by-one negative input.
  The reconstruction error bound is 1e-14 and the inverse bound 1e-13
  in absolute units on this small domain. The inverse routine explicitly
  leaves rank and shape checks to the caller.
* Row-wise similarity uses cosine rounded to float. A (3,4,0) vector
  against (1,0,0) gives 3/5. The maximum and inverse-distance functions
  use the dot product divided by the sum of squared norms minus the dot
  product, giving 3/23 and a distance of 20/23. Inserting a shared zero
  leaves the reduced distance unchanged. For (i,±1) against (1,0), use
  i/(i²+2−i) directly for each of 49 pairs. Compare the rank-one result
  by score and require the first tie for the single-row search.
* Three observations with deviations (−1,0,1) and (−2,2,0) have sample
  covariance 1, standard deviations 1 and 2 and both correlations 1/2.
  Check column standardization, split and concatenate, point and mask
  orientation across word boundaries, unique greedy extrema and integer
  scaling. Random checks use only range, zero variance and a one-cluster
  mean independent of initialization. No distribution claim is made.

## Corrections under review

| ID | Observation on the pin | Proposed behavior and limit |
|---|---|---|
| mfun-001 | A wide rectangle can be symmetric and a tall one can throw | Reject both shapes before comparison |
| mfun-002 | A negative pivot yields NaN and passes the nonpositive check | Raise the same error as for zero |
| mfun-003 | A nonpositive maximum yields index −1 and zero | Keep the first defined score, preserve the empty sentinel |
| mfun-004 | NaN matches finite values within zero tolerance | Preserve paired NaNs and reject a single missing value |
| mfun-005 | Short rows gain zeros and long rows lose values | Reject unequal counts of parsed numbers, including blank rows in numeric input |
| mfun-006 | The CSV file remains open after success and inconsistent width | Close the owned reader on either path |

The file checks include CSV, whitespace delimiters, header skipping,
Base64 and symmetric pair output. Linux descriptor checks require procfs
and retry when garbage collection interferes. Other platforms still
exercise the value and exception paths. Parsing of nonnumeric tokens,
locale policy and general CSV quoting are outside the correction.

All 17 tests ran in both expectation modes on the pin, release, snapshot,
six individual changes and a combined build. The individual changes
affected only the named assertions, including integerForms for mfun-002
and signedRows for mfun-003. All six Java examples were compiled for
Java 8 and executed separately on the three parents, each isolated
correction and the combined build.

## Reproducible cluster coverage

Hosted runs for f451024 and 3352e86 covered one additional branch at
MatrixFunctions.java line 920. The first centre is a random input row.
For rows (1,2), (3,4), (5,6) the middle row is already the final centre,
so the loop can terminate after either one or two iterations. The mean
does not depend on the draw. Retain that test and add the two outer
rows alone. Neither possible starting row equals the mean. The new
case must enter the loop again and then terminate at (3,4). It changes
neither the generator nor its seed.
