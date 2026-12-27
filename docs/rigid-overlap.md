# Rigid PheSA overlap and evaluator copies

[RigidOverlapTest](../validation/java/src/test/java/RigidOverlapTest.java)
checks the objective, derivatives and state of
[EvaluableOverlap](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/phesa/EvaluableOverlap.java).
The state has three exponential-map components in radians followed by
three translations in Å. The objective is negative overlap. Its
pharmacophore weight defaults to 0.5 in the two-argument constructor,
independently of the weight on the supplied alignment.

## Independent geometry and gradient checks

Two antipodal carbon sites give the fit a zero pivot by symmetry. The
reference contains carbon and oxygen. A matching acceptor pair with
reference weight 1.25 contributes a fifth term. A nearby donor must
contribute zero to this feature comparison. The test rotates unit-frame
positions with Rodrigues' formula before adding translation. The 32 poses
per weight include the identity and 31 poses from seed 191. The weights
are 0, 0.23, 0.5 and 1.

For sites with widths a and b, squared displacement D and height H the
positive pair integral is

```text
H² (π / (a + b))^(3/2) exp(−a b D / (a + b)).
```

The model inputs are H = 2.82842712475 and width 2.41798793102 divided
by squared radius, using the pinned carbon and oxygen radii 1.77 and
1.50 stored as floats. The independent sum uses the negative sign and
weights above. A second panel puts a reference volume sphere exactly on
the oxygen. Inclusion doubles that site's two atomic terms and exclusion
cancels both. The fit stays fixed. Separate one-site probes use the two
representable neighbours of the 3.2 Å cutoff and equality. The term
vanishes at and beyond the cutoff. No smooth derivative is assumed there.

The [exponential table](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/phesa/QuickMathCalculator.java)
linearly interpolates at spacing 0.01 in the exponent. Across one cell
the exponential's second derivative divided by its minimum value is
bounded by exp(0.01). The relative interpolation error is therefore
bounded by exp(0.01) × 0.01² / 8, below 1.27 × 10⁻⁵. The test checks
this bound and independently evaluates the two endpoints of each cell
with a 2 × 10⁻¹² absolute summation tolerance.

OCL multiplies the smooth Gaussian derivative factor by the interpolated
overlap. The derivative of the piecewise-linear table itself has jumps.
For each state component the independent smooth integral is differenced
at steps 2 × 10⁻⁵ and 10⁻⁵. The error budget is 1.27 × 10⁻⁵ times the
sum of absolute pair derivatives, plus 2 × 10⁻⁸ for centered-difference
truncation and cancellation. Using the sum protects comparisons when
translation or rotation contributions cancel.

Over the 128 main poses, the largest relative difference from the smooth
integral was 1.250 × 10⁻⁵, and the largest absolute difference from the
independent interpolation was 1.4211 × 10⁻¹⁴. Among 1,536 component
comparisons the largest absolute difference from a smooth derivative
was 2.004 × 10⁻⁴. All stayed within the derived budgets before and after
the copy change. Other controls update ShapeVolume from a conformer,
check atom and feature coordinates, then reassign an atom index and
verify that switching carbon to oxygen updates width and volume.

## alignmentshape-010 · Copy initialization

The public copy constructor and clone return another EvaluableOverlap.
The class describes an objective and gradient evaluated at a pose.
The minimal copy contract is that a copy of a usable evaluator can
evaluate that pose with its original weight. The pin throws a
NullPointerException when the missing rotation center is subtracted.
The relative coordinates and weight are also absent, and three
derivative assignments write the same field. This failure is independent
of any preference about sharing mutable data.

A second issue concerns ownership. Calling setState on the copy also
changes the source's state through a shared array. Independent trial
poses are a proposed compatibility choice. The original public constructor
still accepts its caller's backing array, and getAlignment still returns
the shared alignment object. The proposal delegates to the normal
constructor using a cloned transform and the source weight. This computes
the pivot from the shared fit and creates separate buffers, including the
existing square allocation in the reference site count. No snapshot of
externally edited volumes or thread-safety guarantee is intended.
No in-tree use of these copies was found outside clone. The ordinary
PheSAAlignment search constructs an evaluator directly.

The two copy paths are checked on three common offsets and four weights.
An acetone pair with two carbonyl acceptors is cloned before scoring.
The state tests separately change source, copy and clone, then reevaluate
each pose. A one-carbon example in the draft moves only the copy. The
source translation changes to 1 on the parent before evaluation throws.
With the fix it remains 0, and the superimposed carbon objective is
−17.420863 at feature weight 0.25.

## Verification and backports

JUnit Console with assertions enabled and `--select-class RigidOverlapTest`
passed 7/7 with the original observations on 8b796f0e, 2026.12.2,
4a80692d and merged165. Corrected expectations failed only copyEvaluation,
copyBeforeEvaluation and separatePoses on those builds. The candidate
passed 7/7 on each with the [merged centering change in #230](https://github.com/Actelion/openchemlib/pull/230).
The Java 8 example gave the same before and after results on all four.

The old pin predates #230. A separate backport of the copy change alone
passed 89/91 combined tests. The off-center synthetic case and acetone
copy disagreed because construction on that version moves fit centers.
The original pin, the pin with #230 and the pin with #230 plus this change
each passed 91/91 using their corresponding assertions. The #230 replay
used the existing corrected rigidCenterDiscrepancy test in isolation
from the other [alignment proposals](shape-alignment-audit.md).

Three local negative controls shared the transform, dropped the explicit
weight or reversed the feature gradient sign. They failed two, two and
four focused tests respectively. The copy proposal awaits review.
