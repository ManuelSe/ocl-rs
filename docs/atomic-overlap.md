# Checking atomic volume overlap

[AtomicTableTest](../validation/java/src/test/java/AtomicTableTest.java)
extends the carbon checks in ShapeTest. Run `python3 scripts/project.py test-java`.

For unweighted sites separated by d Å, multiplying the two Gaussians
and completing the square gives an integral of

    8 (π a² b² / (k (a² + b²)))^(3/2) exp(−k d² / (a² + b²))

Here k is 2.41798793102, and a and b are the radii from the twelve
selected VDWRadii entries at the pin, stored as floats. The input
radii and width convention are shared parameters. The calculation
uses no PheSA lookup. For a table interval h = 0.01, linear interpolation
of exp has relative error bounded by h² exp(h)/8, below 1.27 × 10⁻⁵.
This also covers rounding the analytical height √8 to the source decimal.
The weight belongs to the reference only. Exchanging the sites tests
symmetry before unequal weights are applied.

## Two limits of the same calculation

The original range is exercised by 8 × 8 × 64 ordered cases from 0
through 3.15 Å, plus exact squared cutoff checks. The ordinary cutoff
is 3.2 Å. At 6 Å a carbon pair is excluded. Specifying 49 Å² admits it
and causes an attempt to interpolate at index 1389 of a 1000-entry
array. Direct integration gives 2.150683 × 10⁻⁵ Å³.

The prefactor table intentionally stops at iodine. No public limit
was found on MolecularVolume, which builds the heavy sites using
their element radii. A single xenon atom, dimethylmercury, a platinum
complex and cesium chloride each trigger a bounds exception during
self-overlap. The corrected comparison checks 4 × 12 × 64 cases in
both orders plus a sum over each molecular volume. The proposed
fallback computes the prefactor using the existing formula. This
establishes consistency within the model. Parameter suitability and
the intended support boundary need separate review.

The same exception pair was reproduced on 8b796f0e, 2026.12.2
and 4a80692d. Both the isolated and combined builds gave a xenon
self-overlap of 36.61763018167514 Å³ and the predicted carbon tail.
The default cutoff was retained. A separate codec check derives the
lower quantization edge using 13 bits and a range padded by one
millionth at each end. The original point is checked before encoding.
