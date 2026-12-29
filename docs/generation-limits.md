# Automatic pool limits and fragment relaxation

[GenerationLimitTest](../validation/java/src/test/java/GenerationLimitTest.java)
checks the self-organizer separately from the
[torsion selection strategy](torsion-choices.md). The default pool
limit is two raised to the power 1 + f + floor(r / 2), where f counts
eligible free bonds and r counts eligible ring bonds. A linear
34-carbon chain without explicit H has 33 bonds, of which 31 are
internal. Its exponent is 32. An int shift uses only five bits of the
distance, so the calculated limit is one. At exponent 31 the result
is negative. Saturating from 31 onwards leaves smaller counts intact.

The test requests at most three poses with seed 123. Pin, release
2026.12.2, 4a80692d and the prior combined build returned one under
automatic selection. All four produced at least three under limits
eight and Integer.MAX_VALUE. The proposed conformergen-008 produced
at least three in automatic mode on the isolated and integrated builds.
A cap of one still allowed only one. Cancellation and a deadline in
the past both stopped generation. Automatic sampling can take longer.
The initial pool size stays bounded by eight.

## Interaction with distance rules

Limits are ceilings. With caps two and three the unchanged pin returned
two and three. In the combined build the respective counts were one and
two. Applying selforganizer-004 by itself reproduced the latter counts.
Applying either 005 or 006 alone preserved the originals. The 004
[repulsion correction](distance-rules.md) affects which candidates
survive. The two return counts are separate characterization evidence
linked to that ID. They are not a requirement to fill every pool.

## Fragment force field

Start from tetrahedral methane with coordinates 0.72 (x,y,xy) Å for
the four combinations of x and y equal to ±1, carbon at the origin.
An ideal pair of rays has cosine −1/3. Force-field relaxation must
reduce energy, reproduce a fresh energy evaluation and agree with
direct minimization under the same defaults. The C–H lengths must be
between 1.0 and 1.2 Å. Keep the diagnostic 10⁻⁸ absolute target on
each of the six cosines and check their sum against −2.

The first test assumed exact tetrahedral symmetry within this bound
after default minimization. Four of six pairs missed it. The largest
absolute residual was about 1.54 × 10⁻⁷. Direct MMFF94s+ minimization
at 4,000 iterations, gradient tolerance 10⁻⁴ and function tolerance
10⁻⁶ reproduced the provider's coordinates. A separate diagnostic
with gradient tolerance 10⁻⁶ met all six targets and lowered energy
from 0.02638264684 to 0.02638264665 kcal/mol. The test retains both
outcomes. The stopping test uses scaled gradients and displacement.
No constraint in the solver promises a given angular tolerance.

The remaining controls check deadline forwarding without a fixed sleep,
cancellation controller replacement, the 0.90 collision factor for
H, C and O and the carbon fallback for unsupported element numbers.
