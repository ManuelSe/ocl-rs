# Linear algebra audit

`LinearAlgebraAuditTest` covers the original
`com.actelion.research.calc` classes on
`8b796f0e9e24d0e216baf42419806ed62f863ccf` and comparison revision
`24c640def0bdbf40143d8942a677c18f721695d8`.
The available solve entry point is `LUDecomposition.solve(Matrix)`.
Neither revision exposes `calc.QRDecomposition` or `calc.Matrix.solve`.
The separate vendored Smile classes are outside this audit.

## Independent checks

All reference products, transposes, row permutations and residuals use
plain arrays in the test. LU receives a Matrix and copies its contents.
The solve path uses `Matrix.getMatrix(piv, 0, nx-1)` to copy the right-hand
side in pivot order. Both input matrices are checked for unintended edits.
SVD uses its input array as workspace, so every call receives a copy.
Both optional progress and cancellation arguments are null, as in
`KabschAlignment` and `GlobularityCalculator`.

- LU checks require a permutation containing each row once, agreement
  of integer and double pivots, unit diagonal and triangular zeros,
  and reconstruction of the row-permuted input. A tall example forces
  pivot order 1, 0, 2. Edits to returned factors and pivots must leave
  subsequent results intact. Singular square systems, row mismatch and
  nonsquare determinant requests exercise the failure paths.
- The base rows (0, 2, 1), (3, −1, 1) and (1, 1, 4) have determinant
  −18 by cofactor expansion. Two independently supplied solution columns
  and right-hand sides are checked across all six row permutations, eight
  row sign choices and three scales. The determinant changes by the
  permutation sign and product of the row factors. Ten additional
  positive definite tridiagonal systems have diagonal 4, off-diagonal −1
  and determinants given by D₀ = 1, D₁ = 4 and Dₙ = 4Dₙ₋₁ − Dₙ₋₂.
  Each of the 154 solves checks the known solution, the residual against
  the supplied right-hand side, LU determinant and `Matrix.det()`.
- SVD is limited to square and tall inputs. Three normalized Hadamard
  columns and an orthogonal reflection give a known spectrum by left
  and right multiplication of a diagonal matrix. Sign changes, row
  permutation, square transposition and scaling by powers of two
  preserve the predicted singular values up to the known scale.
  Both orthogonality products and U diag(s) Vᵀ are checked. Singular
  vector signs and the basis in repeated subspaces are unconstrained.
- A rank-one outer product has singular values √45 and zero. An identity
  plus an all-ones matrix has spectrum 4, 1, 1. Tests include a zero
  matrix, an exact zero on the diagonal and one-column inputs. The
  condition number is infinite for the nonzero diagonal example and
  NaN for the zero matrix, following Java division. The 3–4–5 norm
  control uses powers of two up to ±900 to expose direct squaring
  overflow and underflow.

For small, well-conditioned cases the maximum allowed absolute entry
error is 64 × 2⁻⁵² × larger dimension × maximum absolute reference entry.
This allows rounding in the decomposition and independent matrix
products while preserving scale across the ±250 binary exponents.
The spectrum uses the leading singular value as scale. Determinants
and finite condition numbers use their expected magnitude. Hypotenuse
tests allow one ulp. Structural zeros, dimensions, pivots and rank use
exact checks. This does not establish accuracy for ill-conditioned data.

## linear-001 · Wide LU factorization

The LU class explicitly specifies an m × m lower factor and an m × n
upper factor when m < n. `wideFactors` checks 1 × 3, 2 × 3 and 2 × 4
matrices, including a repeated-row case. Both unmodified revisions throw
`ArrayIndexOutOfBoundsException` at line 111 while evaluating a diagonal
lookup after the last row has been reached. `pivotedFactors` supplies
square and tall controls.

Short-circuiting that check alone would still leave an invalid shared
dimension in the accessors. The proposed change uses min(m,n) there
and returns false from `isNonsingular()` for wide systems. The corrected
cases check the factor shapes, reconstruction and rejection of
determinant and square solve requests. No least-squares or minimum-norm
solver is assumed.

## Verification

The validation Maven project ran with `-Dtest=LinearAlgebraAuditTest test`
and `-Docl.jar` set to each build. All eight methods passed twice on each
build with zero skips. One method records the observed exception.
All eight passed with the corrected wide-matrix expectations after the
isolated LU change was compiled against the comparison build. Local
checks do not confer independent review.
