# Weight-zero events in the bundled Smile sampler

**smilemixture-002** affects [Mixture.rand](../upstream/openchemlib/src/main/java/smile/stat/distribution/Mixture.java).
It is grouped with [two related distribution changes](gaussian-mixture.md).
The internal rating is S1-A. A boundary draw can return a value outside
the mixture support. This is directly reproducible but requires an
exact endpoint. No production OCL caller was identified. Maintainer
review is pending.

## Reproduction

Use two point masses at 7 and 42 with weights zero and one. The
constructor accepts the weights and their sum is exactly one.
Set smile.math.Math's seed to 2477. Discard 9,335 real draws. The
next number is exactly zero. The inclusive upper-bound comparison
therefore picks the first component despite its empty interval.
The [test](../validation/java/src/test/java/MixtureDrawTest.java) runs
on a separate thread and uses point samplers that consume no extra
draws. The shorter review example uses GaussianDistribution with
zero scale directly. The original prints 7.0 and the patch prints 42.0.

## Independent grid calculation

[MixtureGrid](../validation/differential/MixtureGrid.java) checks the
first 131,073 draws using integer arithmetic. The real generator is
UniversalGenerator. Its denominator D is 2²⁴. For seed 2477 start
with 2, 2, 15 and 111, the latter two from quotient and remainder
on division by 169. Shift the first triple, appending its product
modulo 179. Update the last word by multiplying by 53 and adding
one modulo 169. Take bit five of the product of the two updated
words to form each digit of the 97 initial 24-bit integers.

For draw n starting at one, subtract the word at (33−n) mod 97
from that at (−n) mod 97, modulo D. Store the result at the latter
position. Subtract (362436−7654321n) mod (D−3), again reducing the
output modulo D. This gives the first ticks 9141832 and 1307035,
and the consecutive ticks 14957486, 0 and 11020384 at draws 9,335
through 9,337. The arithmetic is specific to this pinned generator.
The probability assertion itself needs only the zero and the weights.

A threshold at tick k should put k grid points into the lower bin.
Draws 0 through k−1 have total probability k/D. With an inclusive
test, k+1 points are accepted for k below D, including one for
k=0. Use a strict comparison to exclude the upper end and skip
empty bins. Exact interior boundaries therefore change seeded results.
The fallback for accepted but slightly under-normalized weights is
unchanged. This experiment assumes nonnegative weights summing to one.

## Controls and replay

Make three passes with the cutoff one tick below, on and one tick
above each of the first 131,072 draws. Clip at zero and one. Insert
a zero-width component between the bins. Of 393,216 selections,
131,073 are exact cutoffs, including the lower clipped case. There
are two zero-mass events on the original code and none after the
change. Every non-boundary choice is preserved. Require exactly one
component call per draw and check the next tick after each pass.

The small regression and its control were checked in both assertion
modes on the pin, two release builds, upstream 46b34fc3, the previous
pool, the individual fix, the revised pool and both combined trees.
The original assertion at line 37 distinguishes all six unchanged
samplers from all three corrected ones. The adjacent thresholds and
the stream-consumption controls pass on all nine. The grid sweep and
the eight prior Gaussian and mixture tests were run on eight builds
in both modes. The two release builds share one representative here.
Use each build's own moment, likelihood and quantile expectations.

```bash
javac -proc:none --release 8 -cp "$jar" -d "$out" validation/differential/MixtureGrid.java
java -ea -cp "$out:$jar" MixtureGrid original
java -da -cp "$out:$jar" MixtureGrid original
```

With the candidate jar, use the argument `corrected` instead. The
new combined tree bfcbb790 was reproduced in forward and reverse
order with ordinary and squashed integrations. All 448 heads and 492
overlapping pairs were checked against upstream 46b34fc3. This is
merge evidence for those revisions only.
