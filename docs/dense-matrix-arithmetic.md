# Pure Java dense matrix arithmetic

The pinned Smile implementation stores a `JMatrix` in column-major order. Its matrix factory falls back to this implementation when optional Netlib classes are absent. These checks use the Java fallback. They exclude random sampling, decompositions, inverses and singular-value-based norms.

## Element operations and storage

[MatrixElementTest](../validation/java/src/test/java/MatrixElementTest.java) uses two signed 2 × 3 matrices and hand-computed results for addition, subtraction, elementwise multiplication and division. Scalar cases use 2, with every quotient exactly representable. The concrete overloads, generic operands and `DenseMatrix` defaults are checked. A test proxy invokes the interface defaults and delegates primitive access to Java storage. It supplies no expected arithmetic.

* The flat array and column vector constructors reuse their input. The two-dimensional constructor, `copy()`, `array()` and the Java transpose produce independent storage.
* In-place operations return the receiver. Explicit destinations are checked for returned identity, full overwrite and preservation of disjoint inputs. Separate cases reuse the left operand or the backing array of the right operand.
* A 3 × 2 operand has the correct element count but the wrong shape. Mismatched elementwise inputs and destinations must be rejected before writes.
* The tests distinguish signed zero, infinities and NaN replacement. Row and column reductions are checked manually and after transposition. The Frobenius norm case uses 3, −4 and 12, whose squared sum is 169.

## Products

[MatrixProductTest](../validation/java/src/test/java/MatrixProductTest.java) takes each dimension from 1 through 4 independently. All 64 triples are checked with signed integer outer products accumulated in a separate long array. Terms have magnitude at most 25 and each sum has at most four terms. The checks require exact results for ordinary, right-transposed and left-transposed products and for transposing a product in reverse order. The returned storage is modified to detect aliasing. Additional cases cover incompatible inner dimensions and empty products.

A separate 2 × 3 example has row vectors (1, 2, −1) and (3, 0, 2). Both Gram matrices have trace 19. For x = (2, −1, 1), Ax = (−1, 8) so the quadratic form on the column Gram matrix is 65. The vector operations check assignment, accumulation, negative scaling, transpose, destination identity and input preservation.

The projection case follows the multiplication sequence in `smile.regression.GaussianProcessRegression`. The columns (1, 1, 0) and (0, 0, 2) have diagonal Gram matrix with entries 2 and 4. Its known inverse gives a projection that averages the first two components and preserves the third. This checks symmetry, idempotence, trace and application independently of any solver.

## Observations and limits

The symmetry flag is a caller-managed hint. Short vector buffers are clipped by the Java implementation. With the same input and output array, `ax` clears the input while preparing its destination. These are compatibility observations. The numerical checks use distinct, dimension-matched buffers. The `xax` comment refers to a leading submatrix, but the implementation explicitly rejects shorter and longer vectors. No change in the matrix shape contract is assumed.

JUnit Console with assertions enabled passed 14 tests twice on 8b796f0e, and once each on 2026.12.2, comparison parent 4a80692d and union20. All 14 tests detected deliberately altered expectations. The adjacent arithmetic, array, precision and matrix-shape suites passed 22 tests on the pin. Focused source mapping found 129 previously uncalled public signatures. These results cover the supplied matrix classes and leave optional native backends untested.
