# Probe scoring and orientation

Run `python3 scripts/project.py test-java` after setup. The
[probe suite](../validation/java/src/test/java/ProbeScoreAuditTest.java)
uses synthetic, stationary receptors with explicit hydrogens. All
distances are in Å. These isolated feature scores test the public
ProbeScanning workflow used in NegativeReceptorImage.scanProbe.
They do not predict binding affinities or require a docking search.

## Distance and angle controls

Use linear interpolation between independent score knots, in degrees
for angular factors. For the donor–acceptor interaction the heavy pair
has scores 20, 0, −1, −1 and 0 at 0, 2.3, 2.6, 3.1 and 3.4. Add −3
times the hydrogen bond factors. Its distance window rises from 0 to 1
between 1.2 and 1.6, stays at 1 through 2.1, then falls to 0 at 2.5.
The charge multiplier is 2 when both sides carry opposite charge.

* At an explicit donor H vary the deviation from linearity in 5-degree
  steps. The donor factor falls between 30 and 80 degrees. Calculate
  the heavy-atom separation with the law of cosines. Check 1,800 cases
  with neutral or charged N and acceptor probes, each scored twice.
* For a donor probe, place a virtual H one unit toward the acceptor.
  Attenuate each acceptor-neighbor angle between 80 and 100 degrees of
  deviation. Formaldehyde, an ether with two perpendicular substituents
  and formate give 2,550 cases with both donor charges.
* Reinitialize the scanner for six probe types across five receptor
  choices and 46 distances. Compare all 1,380 scores with independently
  interpolated repulsion, buried, nonpolar, metal and hydrogen bond
  contributions. Check an empty binding site in parallel. Excluding
  donor H isolates the heavy-atom contact.
* Absolute error of 3e−13 allows rounding from trigonometric coordinates,
  inverse angles, charge scaling and summation in the interpolation
  regions. Near 0 and 180 degrees the factors are constant.

## coordinates-001 under review

The vectors (0, 0.15, 1.2) and (0, −0.35, −2.8) are antiparallel.
After normalization `Coordinates.cosAngle` gives −1.0000000000000002.
Reversing the second direction gives +1.0000000000000002. Both are
outside the domain of acos. At a carbonyl oxygen placed at the origin
the first vector locates the carbon, the second a donor probe. The
distance lies on both plateaus, so the score is −1 − 3 = −4. Instead
NaN is returned and the probe fails a numerical cutoff. Three helper
settings give the same result. A nearby off-axis probe scores −4.

The same common method supplies all five affected callers on the pin.
Direct tests check ProbeScanning, AngleConstraint, HBTerm, MetalTerm and
SimpleMetalTerm with both directions. The expected full metal score
is −6 and the hydrogen bond score is −3, each zero in the opposite
orientation. A restraint set exactly at the finite input angle should
have zero energy and gradient. The separate [force-005](vector-geometry.md)
case uses MMFF Vector3.

The isolated correction clamps the quotient after the existing
zero-length guard. Nonfinite NaNs continue to propagate. The control
spans 905 angle and length combinations plus zero, a length that
underflows, signed zero and nonfinite inputs. An additional scratch
comparison used (i,j,k) and its positive and negative copies for
i = 1…24, j = −24…24, k = −8…8. Scale both vectors by each of
1e−200, 1e−160, 1e−150, 0.1, 1, 1e150, 1e160, NaN and +∞. Of 359,856
pairs on each build, 19,594 overshot at each end. The correction
bounded all of them. All 320,668 other results agreed under
Double.doubleToLongBits including 119,952 NaNs and 39,984 zeros.
This check makes no claim that overflow or underflow in unscaled
vector norms has been resolved.

## Frames and local verification

[DockingFrameAuditTest](../validation/java/src/test/java/DockingFrameAuditTest.java)
checks that both getCOM overloads average the non-negligible atoms with
equal weights. For C–O with one explicit H, the second-moment routine
includes H and uses the supplied origin. Check every matrix element.
The orientation check uses 24 rotations of three antipodal pairs on
orthogonal axes of lengths 5, 1 and 2. Distinct moments fix the order
of the axes. Check orthonormality, determinant +1 and all transformed
coordinates without choosing eigenvector signs. An absolute 1e−13
allows for SVD and rotation rounding at these scales.

With assertions enabled, all seven tests passed twice on pin
`8b796f0e` and once on `4a80692d`. With PIN false in a temporary
probe test copy, only roundedProjection failed on each unmodified
build. All seven passed with the isolated Coordinates correction.
The Java 8 draft example printed NaN before and 180 degrees after
on both builds. Removing charge doubling in a temporary pin copy
failed three probe methods. Omitting H from the second moment failed
centroidAndMoment. No upstream code was edited.
