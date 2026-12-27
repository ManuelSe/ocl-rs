# Floating point comparisons in bundled Smile

The comparison functions are in `smile.math.Math`. The scalar overload
uses relative error after exact equality. Array overloads use absolute
tolerances. These contracts deserve separate controls. The scalar
comparison is also used for split decisions in `RegressionTree`. No
specific tree prediction change is inferred from these examples.

## Independent checks

* **precision-001**. Opposite infinities differ in sign and cannot denote
  the same number. Their absolute difference and the computed allowance
  are both infinite. The pin returns true in both orders. The isolated
  patch rejects unmatched infinities after exact equality. Both signed
  zeros and matched infinities still compare equal. Scalar NaN remains
  unequal to itself.
* **precision-002**. A missing value in one vector cannot be within a
  finite tolerance of a measured number. The expression `abs(x-y) > eps`
  is false with a NaN operand. The pin therefore accepts the mismatch in
  both vectors and matrices. The patch checks for a single NaN first.
  Matched missing entries retain their prior behavior. Float and double
  cases include both argument orders and values on the tolerance boundary.

The draft examples each print true on the pin, release and development
build and false on the respective correction and combined build.
`PrecisionTest` keeps challenge and control methods separate.

A supplementary sweep uses all 121 ordered pairs of signed infinities,
signed largest finite values, ±1, signed minimum subnormals, signed zero
and NaN. For another 100,000 pairs, Java Random with seed 184 supplies raw
double bits for the first operand and on odd iterations for the second.
Even iterations use the next representable value above the first.
The scalar oracle accepts exact equality or a finite difference within
2⁻⁵² times the smaller magnitude. Array oracles allow paired missing
entries, equality or absolute errors within 1e-10 for doubles and 1e-7f
for float projections. Each pair counts once if either a vector or its
one-row matrix disagrees.

| Build | Scalar mismatches | Double pairs | Float pairs |
| --- | ---: | ---: | ---: |
| Each of the three upstream builds | 2 | 80 | 80 |
| Scalar correction | 0 | 80 | 80 |
| Array correction | 2 | 0 | 0 |
| Both corrections | 0 | 0 | 0 |

## Scalar contracts

`ScalarMathTest` checks delegation with signed zero and canonical NaN
bits. Agreement with Java library delegates checks API fidelity only.
Exact anchors include integer boundaries, powers of two and small
factorials. Pascal's recurrence supplies 325 independent binomial
coefficients through row 24. Logarithms of these integers and factorials
through 18 use absolute bounds of 5e-14 and 3e-14 respectively to allow
roundoff in sums and differences of logs. Invalid arguments exercise
the separate zero and exception paths. Powers of two permit 8e-15
absolute error in base conversion. Logistic complements permit 3e-16
around one. The exact tail constants document the saturation convention.
