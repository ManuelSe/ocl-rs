# Rotation vectors and matrix derivatives

[RotationVectorTest](../validation/java/src/test/java/RotationVectorTest.java)
exercises
[ExponentialMap](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/alignment3d/transformation/ExponentialMap.java)
and [RotationDerivatives](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/alignment3d/transformation/RotationDerivatives.java).
The earlier [alignment](alignment-audit.md) and [transformation](transform-panel.md)
tests cover quaternion products, axis-angle construction and transformation
sequences. Run `python3 scripts/project.py test-java` after central registration.

## Convention and independent checks

As in [Grassia's parameterization](https://www.tandfonline.com/doi/abs/10.1080/10867651.1998.10487493),
the rotation vector encodes the axis and the angle in radians. OCL acts on
row vectors. A positive quarter turn about Z therefore takes X to Y.
The independent Rodrigues matrix uses a skew matrix K for a unit axis
and the expression I + sin(t) K + 2 sin²(t/2) K². This avoids subtracting
nearly equal cosines at the origin. Compare the resulting matrices,
their inverse products and the unit norm of the returned quaternions.

The three-scalar constructor retains the supplied vector, including
angles above π. This matters when differentiating the original vector.
The Coordinates overload folds the angle into the principal interval
in place and retains that reference. Tests check these distinct
contracts, both signs at half turns, full turns and both sides of
the 10⁻⁶ small-angle threshold.

At zero, each derivative is its exact skew generator. On the Z axis
check the signed derivatives of sine and cosine directly. Compare
all three derivatives on 86 vectors, including 64 generated with
seed 86, to a symmetric five-point difference of the independent
rotation. Also differentiate row orthogonality, requiring each
component of D Rᵀ + R Dᵀ to vanish.

Absolute matrix and tangent tolerance is 10⁻¹⁴ for these bounded
binary64 examples. The five-point stencil uses a step of 0.0002
radians. Its fourth-order term scales with the fourth power of
that step and subtraction amplifies roundoff roughly as machine
epsilon divided by the step. Allow 2 × 10⁻¹¹ absolute error in the
difference check. Near zero the direct rotation-vector checks use
a separate relative bound of 2 × 10⁻¹⁵ or an absolute bound of 10⁻³⁰
for components at 10⁻¹⁶.

## Pending differences

Tracked `PIN` assertions describe observations. A separate copy
checks the proposed changes.

* **expmap-001** (`identityNeighborhood`). For the quaternion
  (−1, 0, 0, −10⁻¹⁶), a Z angle of about 1.15 radians is produced
  instead of about 2 × 10⁻¹⁶. The long arc rounds to a full turn.
  Dividing by the sine of its half angle amplifies roundoff. For
  positive scalar values, small angles can instead become zero.
  Select the short arc first, normalize the vector part directly
  and keep a separate zero-vector case. This also makes equivalent
  scaled representations agree. A first diagnostic incorrectly
  assumed exact cancellation of sine for a negative scaled rotor.
  The pin-only diagnostic now accounts for the ratio of the two
  half-angle sines before folding. The corrected spatial expectation
  and its 10⁻¹⁴ tolerance remain independent of that calculation.
* **rotationderivatives-001** (`changedLength`). The input array
  remains live. Same-length direction changes work, but an edit
  from zero to π/2 about Z gives approximately −1.123428 for the
  derivative of the first diagonal, where −1 is expected. Refresh
  the angle and half-angle terms if the current length changes.
  This retains the observed live behavior. EvaluableOverlap and
  EvaluableFlexibleOverlap create fresh arrays for each set of
  three derivatives. The finding concerns reuse after a change.

## Verification

Eight tests were checked with both expectation sets on pin
`8b796f0e`, release 2026.12.2 and snapshot `4a80692d`. Original
expectations differed in zero, one and two named tests for unchanged,
individual and combined builds. Proposed expectations differed in
two, one and zero. Applying the patches in either order gave identical
source. Both draft examples matched their stated results before,
individually and together on all three versions.

An additional seed-86 probe used 2,048 Gaussian-derived unit axes,
alternating small and ordinary angles. Compare basis vectors using
cross products for factors 1, −1, 0.5, −8, 10⁻²⁰⁰ and −10²⁰⁰.
Original discrepancies, including non-finite results at extreme
scales, numbered 9,395 of 12,288. The largest corrected component
error was below 1.6 × 10⁻¹⁵. Reusing one derivative calculator
differed from a fresh one on 1,254 vectors before and none after
the derivative change. All 55,296 fresh derivative entries were
bit-identical across the four pin builds. These synthetic probes do
not establish general behavior at floating-point limits or in full
optimization trajectories.

Focused JaCoCo covered 43/49 ExponentialMap lines, 10/12 branches,
all 58 RotationDerivatives lines and 4/6 branches. An initial
standalone neighboring-suite run lacked Gson and used the wrong
fixture directory. With the project dependency and working directory
restored, all 32 existing alignment, transform and shape tests passed
on the combined pin build. Branch-local `python3 scripts/project.py verify`
passed with 678 tests and 119 earlier differences before central
registration. Rust remains blocked.
