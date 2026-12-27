# Statistical torsion scores and angular lookup

[TorsionPotentialGridTest](../validation/java/src/test/java/TorsionPotentialGridTest.java)
checks the COD data on 8b796f0e and two comparison builds. Run
`python3 scripts/project.py test-java` after setup. The resource files
are model inputs. The checks establish histogram, score and derivative
behavior without making a claim about statistical representativeness.

## Full-circle expectations

Read `torsionID.txt` and `torsionBins.txt` directly in file order from
the [pinned COD resources](../upstream/openchemlib/src/main/resources/resources/cod).
Each identifier is unique. Map slot i of a full 72-bin circle into
the stored symmetry sector using the following integer rules.

| Stored bins | IDs | Index for slot i |
| ---: | ---: | --- |
| 72 | 2,452 | i |
| 37 | 3,903 | min(i, 72 − i) |
| 36 | 234 | i mod 36 |
| 19 | 793 | min(j, 36 − j), with j = i mod 36 |

Each stored histogram peaks at 127. The expanded arrays contain
531,504 counts including 383,172 zeroes. Normalize each by its own
sum and average the resulting probabilities at every angle with
compensated summation. All 7,382 records contribute equally, including
2,262 whose expanded sum is below 500. The model exposes a cutoff
constant but the fitted distribution includes these records. The
counts have already been rescaled.

For bin probability p and reference probability r compute
`log(r + 0.0001) − log(p + 0.0001)`. The result is a dimensionless
score. Its sign distinguishes enrichment from depletion. Compare every
score and all raw and total counts. Missing string and null keys return
null. The map is keyed by strings and the two numeric overload probes
also return null. No numeric ID conversion is specified.

## torsion-004

The butane ID from `BondRotationHelper` is at zero-based record 227.
At 177.5° the potential's bin 35 has p = 40/273 and
r = 0.038285896379289, giving −1.340155094774052.
The fitted value is slightly different after smoothing.

| Degrees | Unchanged discrete observation | Proposed discrete score |
| ---: | --- | ---: |
| 2.5 | 0.184890, bin 13 | 6.246018, bin 0 |
| 177.5 | Exception at index 888 | −1.340155, bin 35 |
| 357.5 | Exception at index 1788 | 5.635242, bin 71 |

`SplineFunction.getDiscreteValue` rounds a distance divided by 0.2
to select a bin. `StatisticalTorsionPotential` uses this same class
for a 5° grid. The older distance conversion is used to inspect the
pin's stored values at 0.2i as a separate compatibility probe. The
angular failure itself is checked directly in degrees.

**Choice for review.** The proposed override indexes a torsion by
floor(angle / 5) on [0°, 360°). Every bin is tested at its left edge,
midpoint and 0.01° below its right edge. This uses the fitted grid
centres at 2.5°, 7.5°, …, 357.5°. As noted in the
[conformer API audit](conformer-api.md), the raw TorsionDB documentation
instead describes centres at 0°, 5°, …, 355°. Both sequences map to
indices 0 through 71 under this choice. For fractional inputs between
centres, the proposed boundary follows the fitted grid. No histogram
is shifted. The discrete lookup remains nonperiodic at 360°.

The change adds a protected index method with the existing default for
distance splines. Only angular potentials override it. No production
caller of the discrete getter was found in OCL. External callers using
the 0.2i workaround would need to pass actual degrees. Continuous scores,
their derivatives and the [known seam](torsion-seams.md) are unaffected.

## Independent polynomial and derivative checks

For each of 524,122 cubic segments take four values a,b,c,d at offsets
−1.5, −0.5, +0.5 and +1.5 degrees from its midpoint. Cubic interpolation
and differentiation give exact stencils in real arithmetic.

* Midpoint value is [9(b + c) − (a + d)] / 16.
* Midpoint slope per degree is [27(c − b) − (d − a)] / 24.
* Third derivative is d − a − 3(c − b).

At the left knot of each segment the difference between the discrete
target and the fitted value equals 1.5λ times the jump in third
derivative. For uniform spacing h and knot half-curvatures q this jump
is twice the second difference of q divided by h. The smoothing
residual uses three times that same difference divided by h, multiplied
by λ = 0.005. Use zero exterior third derivative at the first knot.
The rightmost knot has no following segment. Its discrete score is
checked directly, without imposing a new [endpoint condition](spline-boundaries.md).
The absolute tolerance of 2e−12 allows different summation and logarithm
orders and cancellation in polynomial differences.

## Verification

All three methods passed twice on the pin and once on 2026.12.2 and
4a80692d for both original and corrected observations. Only
`discreteDegrees` failed with corrected assertions on unchanged parents.
The pin passed 57 targeted tests before and after, including the combined
run with interaction-006 and interaction-007. Three scratch mutations
were detected, excluding low totals from normalization, moving the
knots by half a bin and tripling the smoothing coefficient.

The [spline compatibility capture](spline-boundaries.md) compared
1,227,587 score and slope pairs per build, including both distance and
torsion curves. The isolated change and combined spline changes on all
three builds retained the prior SHA-256
`33bd7f55f4877258e5bee4c944d18770b2d25b7dcedfacea482a4732a3aacf13`.
The standalone example produced index 888 on each original and
−1.340155 with the isolated correction. The proposal awaits review.
