# Covariance with a common offset

## smilecov-001

Adding 2⁵² to (0,1,1) and (1,1,0) is exact in binary64. All pair
differences are unchanged. With three rows, covariance is the sum of
the three unordered pair difference products divided by six. The
products are 0, −1 and 0. Each diagonal numerator is 2. The expected
off-diagonal covariance is therefore −1/6, the diagonal variances are
1/3 and the correlation is −1/2.

On the pin, release fca222ea and review parent 4a80692d, the example
gives approximately −1/6 and −1/2 before translation, then **+1/2
for both**. The same effect occurs on the combined proposals before
the centering change. The rounded column mean cannot retain the
fractional part of the exact value. The residual sums left after
subtraction bias the cross product.

[MatrixLocationTest](../validation/java/src/test/java/MatrixLocationTest.java)
keeps the observations separate from the proposed results. A supplied
centre is a separate contract. When both centres are specified as the
offset itself, the product sum is one and the covariance is +1/2. The
explicit overload must retain that result even if a different sample
mean would be a better estimate. No internal caller of these matrix
methods was found in the Smile sources. S2-A reflects a public
numerical error on a reproducible example. Its prevalence is unknown.

## Candidate and controls

Let the residuals after subtracting the rounded column means be r and s.
The centred product sum equals Σ rᵢ sᵢ − (Σ rᵢ)(Σ sᵢ)/n by expansion.
Apply this identity only to estimated centres. The correction is shared
with the [vector calculation](vector-scale-review.md). Reuse the normal
sample divisor n−1. No clipping or rescaling of the original data is
required. Overflows in forming the means or the products are outside
this test.

[MatrixLocation](../validation/differential/MatrixLocation.java)
constructs seven sample sizes, 64 integer pairs per size, nine column
scale pairs and three common offsets before scaling. All sample
differences remain exact. The oracle uses integer unordered pair
differences before applying powers of two. At most 31 observations
are summed. The tolerance of 5 × 10⁻¹³ in correlation units allows
for roundoff in the two passes and normalization. For covariance,
multiply that tolerance by the product of the expected sample standard
deviations, including on near-zero cross terms. The supplied-centre
products must agree exactly. Check symmetry and input preservation.

| Offset | Original mismatches out of 4,032 | Proposed mismatches |
| --- | ---: | ---: |
| 0 | 0 | 0 |
| 2³⁰ | 0 | 0 |
| 2⁵² | 4,014 | 0 |

Each of two passes gave this result on the pin, release, parent,
combined build without this change, then the isolated and combined
corrections respectively. The pooled arithmetic group reproduced
the corrected counts. The focused and integrated builds both passed
six matrix and vector JUnit checks including the translated Pearson
case, which also needs the variance change.

A separate diagnostic paired a constant positive x with row number
i starting at zero for sizes 3 through 256. Across 2,032 inputs the
original variance was exactly zero only 353 times. The corrected
value was zero throughout and the corresponding correlations were
undefined. The number of nonzero off-diagonal products fell from
191 to 154. The largest absolute covariance divided by x times the
sample size fell from 1.25 × 10⁻³¹ to 4.75 × 10⁻³², rounded up.
No claim of exact cancellation is made for all constant data.

Run the probe with the original count vector shown below. Supply
`'[0, 0, 0]'` for the proposed code. The constant diagnostics are
reported separately.

```sh
tmp=$(mktemp -d)
javac -proc:none -cp "$CP" -d "$tmp" validation/differential/MatrixLocation.java
java -ea -cp "$tmp:$CP" MatrixLocation '[0, 0, 4014]'
```
