# Matrix storage and conversion

[MatrixStorageTest](../validation/java/src/test/java/MatrixStorageTest.java)
covers [com.actelion.research.calc.Matrix](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/calc/Matrix.java).
The separate Smile type is outside this panel. Run
`python3 scripts/project.py test-java` for the pinned behavior.

## Controls

A two-by-three array with entries 1 through 6 distinguishes row and
column order. Check all four indexed submatrix overloads, repeated
indices, the transpose involution and an independently calculated Gram
matrix. Row and column updates include shared input, shape errors,
explicit copies and padding on resize. Scalar, columnwise, elementwise
and matrix multiplication have separate witnesses.

A horizontal double vector shares its input. A vertical double vector
copies. The flat constructor and direct row accessor share storage. The
ordinary constructor, copy constructor, getRowCopy and getArrayCopy
are isolated. The false flag on the flat constructor is rejected.

## Pending review

| ID | Pinned result | Independent expectation |
|---|---|---|
| matrix-003 | ArrayStoreException copying primitive bytes into doubles | Signed widening for all byte values in four shapes |
| matrix-004 | Negative integers move toward zero in getColAsInt | Exact integer round trips and nearest rounding with half ties toward positive infinity |
| matrix-005 | A short prefix can run past the supplied vector and a longer vector can match | Membership requires the complete row |
| matrix-006 | NaN can match any finite entry in approximate comparisons | Reject NaN operands and preserve equal infinities |

The integer column check includes 1,285 samples plus adjacent half
boundaries, NaN and saturation. The whole-array integer accessor keeps
its distinct truncation and range checks. The equality checks cover an
exact finite threshold and its preceding double. No tolerance changed.

Both expectation sets ran on 8b796f0e, fca222ea, 4a80692d, the four
isolated candidates and the cumulative snapshot. All 16 runs of 11
methods matched their expected outcomes. Each proposal affected just
one named test. The four examples were also compiled for Java 8 and
verified on the three unchanged builds, isolated fixes and combined build.
