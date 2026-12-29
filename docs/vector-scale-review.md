# Vector ranges, centering and relative scale

[VectorScaleFlow](../validation/regression/VectorScaleFlow.java) checks
the interaction of four draft groups on one class, `smile.math.Math`.
[VectorResidualTest](../validation/java/src/test/java/VectorResidualTest.java)
records a related covariance error on the pin. These are public numerical
API results. No downstream prediction impact was measured.

## Pooling and conflicts

The following four local review heads share parent 4a80692d9. Each bit
identifies an original group before further pooling.

| Bit | Group and head | Contribution |
| --- | --- | --- |
| 1 | smilearray-group-002, 6e6deb086 | Integer mean, products and median absolute deviations |
| 2 | smilemath-group-003, 1f3fe8af4 | Distances and sample variance |
| 4 | rescale-group-001, d2c905b34 | Requested ranges and finite vector directions |
| 8 | smilecorr-group-001, 7b8e413e5 | Rank statistics and the double Pearson denominator |
| 16 | Additional vector correction tested locally | Covariance residuals |

Pool 1, 2 and 8 with the residual correction. A translated integer Pearson
calculation exercises both the widened mean and variance. With a translated
double vector even a correct variance can leave a wrong Pearson denominator.
The covariance calculation can then produce a correlation outside the
mathematical range. Keep scaling separate. Scaling to an ordinary interval
can conceal the other defects, so always check the original vectors too.

Each group head matched its isolated Java source. Three-way merging
`Math.java` with `git merge-file` in all 24 orders gave 72 clean steps,
each byte-identical to the corresponding intended combination. **A short
patch replay can still modify the wrong overload.** In a separate experiment,
both GNU patch with zero fuzz and plain `git apply` placed the original
three-context-line Pearson hunk on the float overload after either 1 or 2,
and the int overload after both. All three methods share the local context.
Including the double method signature in the hunk fixed bare replay. The
combined review build at 6aa99d187 already targeted the double overload.

## Independent checks

For two samples of length n the sum of pairwise difference products over
i < j equals n times the sum of centered cross-products. Divide by
n(n − 1) for the sample covariance. For the ordinary panel each coordinate
is an integer from −2 through 2 divided by 8. The probe computes all three
pair products with integer arithmetic on the unscaled differences. For
correlation the positive scale factors cancel. Ties and constants stay
in the panel. A constant column gives an undefined correlation.

All 125 × 125 ordered pairs passed in all 16 original combinations, pin
8b796f0e, release fca222ead, the combined review build and five extension
builds. The residual correction left the covariance bits unchanged across
this ordinary grid. The comparison allows eight ulps at the squared
coordinate scale of 1/16 for absolute covariance error, including exact zero,
and 16 ulps at one for correlation. The grid result does not imply bitwise
stability for arbitrary inputs, especially after changing variance.

Other probes use exact powers of two. The exponent set is −400, −300,
−260, −245, −100, −5, 0, 40, 100, 245, 260, 300 and 400. For u = 2ᵉ
translate (−u, 0, u) and its reverse by 2³²u. Variance is u², covariance
is −u² and correlation is −1. The raw exponent −260 is intentional. Its
variance product 2⁻¹⁰⁴⁰ is subnormal but remains exact. The five cases
where it vanishes or overflows are −400, −300, 260, 300 and 400.

| Check | Parent misses | Corrections required for zero misses |
| --- | ---: | --- |
| Integer Pearson with offsets 2²⁹ and 2³⁰ | 2/2 | 1 + 2 |
| Centered double Pearson | 5/13 | 8 |
| Translated variance | 13/13 | 2 |
| Translated double Pearson | 13/13 | 2 + 8 |
| Requested range [−1,1] at nonnegative exponents | 7/7 | 4 |
| Unit directions at ±600 and ±800 | 4/4 | 4 |
| Offset pair at 2⁵², covariance | 1/1 | 16 |
| Same pair, Pearson | 1/1 | 2 + 16 |

The requested-range check also inspects the endpoints. Correlation alone
passed on both the incorrect [0,1] and requested [−1,1] outputs. Integer
endpoint distances, self-products, MAD and Kendall checks distinguish
the groups independently. Explicit overflow of an int-returning sum
continues to be permitted to throw.

## Residual means

For a = 2⁵² take x = (a, a + 1, a + 1), y = (a + 1, a, a + 1). Adjacent
values are distinct but their exact mean a + 2/3 falls between doubles.
The three pairwise difference products sum to −1. The self-products
sum to 2 in each column. Thus sample covariance is −1/6, variance is 1/3
and Pearson correlation is −1/2.

| Build | Covariance | Correlation |
| --- | ---: | ---: |
| Pin and comparison parent | 0.5 | 5.551115123125783E−17 |
| Existing four groups or combined review build | 0.5 | 1.5 |
| With vector residual correction as well | −0.16666666666666663 | −0.4999999999999999 |

If dx and dy are deviations from the computed means, the exact centered
sum is Σ(dx dy) − Σdx Σdy / n. The proposed change tracks both residuals
in the existing pass. Divide the larger-magnitude residual by n first for
mixed scales and symmetric multiplication order. Skip a zero residual
or a nonfinite cross-product or correction. This avoids clipping Pearson
values, which would conceal the sign error. A self-correlation may still
differ from one by an ulp. Inputs whose means or unnormalized products
overflow remain outside this correction.

The JUnit panel compares 225 placements and binary scales, including
opposite exponents and exchanged columns. The eight-ulp bound covers the
final three-operation cancellation and sample division. It includes an
integer control at 2²⁹ where the original total fits int, plus float,
zero, constant, NaN and rejected length controls. All four pinned tests
passed on pin, release and parent. Corrected expectations failed exactly
`translatedCrossProducts`, `integerResiduals` and `translatedPearson`
on those builds. The vector correction alone passed 3/4, leaving
`translatedPearson`. The focused and combined extended builds passed
4/4. The remaining control `centeredPairs` passed throughout.

## Replay

Compile on Java 21. Put a source overlay ahead of the corresponding JAR
on the runtime classpath. Use mask 0 for the parent, 15 for the four
original groups, 16 for the vector correction alone and 31 for all
corrections. Omitting the numeric mask surveys the build.

```sh
javac -cp "$PIN" -d "$OUT" validation/regression/VectorScaleFlow.java
java -ea -cp "$OUT:$CP" VectorScaleFlow "$MASK"
```

The numbered run checks observed failures alongside the independent
assertions. Use `PIN = false` in a temporary JUnit source copy for the
coordinated change. Review of matrix overloads is separate.
