# Fragment complexity at the first fitted size

The public MolecularComplexityCalculator documents NaN when a score
cannot be calculated. The [summary](fragment-peaks.md) fits a slope at
a central point with one neighbour on each side. At least three sizes
are required. For a chain of b heavy-atom bonds the requested sizes run
from 1 through floor(b/4) + 1. The first supported fit is at eight bonds.

## complexity-003

Use CCCNCO with five bonds. A connected path of k bonds corresponds to a
window of k + 1 letters, identified with its reverse. The one-bond types
are CC, CN and CO. The two-bond types are CCC, CCN, CNC and NCO. The ends
of the path differ and no sites are equivalent. The first maximum is at
size 2. The weighted area is ln(ln(12)/2), the fraction of bonds is 2/5
and the nonsymmetric fraction is one. No slope is defined.

The pin multiplies these factors by the initial value −10000 and returns
−868.3516512215228. Where the area is zero, a signed zero can conceal the
same problem. The proposal checks the available sizes before generation.
A summary constructed directly from a short table keeps its counts and
reports NaN for slope and score. No two-point estimate is substituted.

At eight through eleven bonds the tested chains have counts 3, 4, 4.
The slope is ln(4/3)/2 and the first maximum is still at size two.
At twelve through fifteen bonds a fourth count of five adds a second
candidate slope ln(5/4)/2, which is smaller. The area now includes
ln(ln(4)) and ln(ln(20)/2) and the maximum count is at size four.
[ComplexityBoundaryTest](../validation/java/src/test/java/ComplexityBoundaryTest.java)
checks each count by window enumeration. Absolute tolerances of 1e−15
for the fitted scores and 1e−12 for the much larger sentinel product
allow rounding in logs and multiplication. The direct summary tests
also vary row order, input direction and helper preparation.

## Public replay

The public calculator allocates a large fragment pool. Run the facade
check separately with a suitable heap. Use the pinned JAR for the first
command and the isolated or combined proposal JAR for the second.

```sh
java -Xmx4g -XX:+UseSerialGC -XX:ActiveProcessorCount=2 -cp "$PIN" validation/differential/ComplexityPaths.java pin
java -Xmx4g -XX:+UseSerialGC -XX:ActiveProcessorCount=2 -cp "$FIX" validation/differential/ComplexityPaths.java corrected
```

[ComplexityPaths](../validation/differential/ComplexityPaths.java) tests
both directions and neighbour, ring and CIP preparation for each bond
count. All 48 fitted scores matched bit for bit. All 48 short cases
returned NaN on the proposed build, including the zero-bond control.
On the pin, 18 cases with one to three bonds failed earlier in
[generation](fragment-generators.md). Use mode `generator` with the
combined proposals at tree 1e7d10c7 to check the existing generator
correction alone. It eliminates the exception but leaves the absent
slope. The five-bond example reproduces without that interaction.

The seven builds were the pin, 2026.12.2, 4a80692d, 46b34fc3, the
isolated correction and the combined proposals before and after the
change. The draft is S2-A. The cumulative peak count and printed
headings have independent contracts and remain separately reviewable.
No claim is made about the chemical validity of the scoring formula.
