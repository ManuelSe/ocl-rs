# Rigid and flexible PheSA alignment

`ShapeAlignmentAuditTest` exercises the Java pin
`8b796f0e9e24d0e216baf42419806ed62f863ccf`. Eight cases cover fixed poses,
rigid search, flexible refinement and descriptor scoring. Four cases record
discrepancies. Their assertions describe the unmodified implementation.
The scientific requirements below remain separate from those observations.

## Inputs and independent checks

The fixtures are synthetic ethanol and 1-butanol, built with explicit H,
oxygen first and carbon indices increasing down the chain. No structure
is drawn from a search or private dataset. Carbon substituents have ideal
tetrahedral directions, with C–C 1.53 Å, C–O 1.43 Å and C–H 1.09 Å. The
oxygen hydrogen offset is (−0.32, −0.90, 0.10) Å. A 120° rotation about
C2–C3 changes the terminal butanol group from anti to gauche while preserving
its bonds. The OH groups supply real directional pharmacophore features.
The empty-feature defect in shape-001 is outside these cases.

The test independently integrates pairs of unweighted heavy-atom Gaussians.
For widths `a = 2.41798793102/r²` and `b`, each product integrates to
`8(π/(a+b))^(3/2) exp(−ab d²/(a+b))`. Use the model radii C 1.77 and
O 1.50 Å, and exclude distances at or above 3.2 Å. This follows by
completing the square. The implementation's exponential lookup is bypassed.
The 5e−5 score allowance covers interpolation in both numerator and
denominator for these poses, consistent with the single-pair error budget
in [the Gaussian tests](shape.md). With self integrals A, B and cross
integral C, the expected shape scores are

| Mode | Score |
|---|---|
| TANIMOTO | C / (A + B − C) |
| TVERSKY | C / (0.05 A + 0.95 B) |
| REFTVERSKY | C / (0.95 A + 0.05 B) |

These directional ratios may exceed one. Only fixed-pose shape reciprocity
with exchanged denominators is required. Heuristic search results can depend
on order. The weighted total must equal the sum of the returned contributions
with coefficients w and 1−w. The additional volume contribution is zero.

* `centeredGaussianControl` sets each arithmetic heavy-atom mean to zero.
  It checks all three denominators, endpoint weights, exchange of directions,
  and zero direct overlap at 12 Å separation.
* `flexibleTorsionControl` starts with superposed butanol backbones and
  different terminal torsions. The rigid reference must be unchanged and
  the fit graph preserved. The terminal distance changes from below 3.3 Å
  to above 3.7 Å and direct shape similarity improves by over 0.1. The
  same run is replayed to 1e−10 with the engine's fixed seed. This is a
  fixture-specific check on a reachable, low-strain pose.
* `singlePoseControl` checks fixed coordinates, descriptor count and planar
  rejection for three constructors. `explicitWeightControl` exercises
  descriptor creation and alignment, including the flexible option, default
  weight and explicit override. Stored double contributions are checked before
  comparison with the public float result.

## Discrepancies pending review

### alignmentshape-001 · Flexible rescoring reverses the pair

`flexibleOrderDiscrepancy` uses prealigned 1-butanol as reference and
ethanol as fit. The reference stays unchanged. In both directional modes
the final four contributions match a fresh rescore of the returned pose
with the molecules reversed. `FlexibleShapeAlignment.getSimilarity` uses
the configured fit weight on the flexible molecule during selection, while
`getResult` reverses the two constructor arguments. This changes which
self-overlap receives 95% of the denominator.

In TVERSKY mode the reported shape contribution was 0.586457 and the
forward rescore was 0.746994. Correcting the order alone made those agree.
Independent verification of the absolute score also needs the centre
correction in alignmentshape-004. With both corrections the observed
contribution was 1.102542 and the direct integral ratio was 1.102540.

### alignmentshape-002 · Weight-only overload generates conformers

`singlePoseDiscrepancy` shows that `DescriptorHandlerShapeOneConf(0.25)`
produces multiple volumes for a single supplied 3D butanol pose and succeeds
on planar input. The superclass weight-only constructor enables ensemble
generation. The other single-pose overloads use the supplied coordinates
and reject planar input. No particular generated count or coordinates are
required. Passing the single-conformation flag restores both behaviours.

### alignmentshape-003 · Constructor weight is absent from scoring settings

`constructorWeightDiscrepancy` requests 0.25 with
`DescriptorHandlerShape(true,0.25)`. The handler getter confirms that
value. The active PheSA settings retain 0.5 and the reported similarity
0.807441 is the equal-weight mean of the actual contributions. Initializing
the settings from the argument instead produces 0.727062 with the isolated
patch. Each result is checked using its own aligned pair because the
weight can affect the search. Both constructor issues arise on the original
objects, independently of the thread-copy issue in shape-003.

### alignmentshape-004 · Rigid evaluation moves fit centres

`rigidCenterDiscrepancy` first evaluates two identical gauche poses without
optimization. The identity score is 0.249937. The fit atom and feature centres
move by 2.294672 Å because `EvaluableOverlap` subtracts their arithmetic
heavy-atom mean through references to the original coordinates. An additional
fixed rotation and translation checks whether applying the returned sequence
reproduces the reported shape score.

For the in-place search the fit is moved by (x,y,z) → (8−y,x−4,z+3).
The reference stays fixed. The reported similarity rounds to 1 but each
returned atom is displaced by about 0.195 Å and the independently integrated
shape score is 0.988823. Preprocessing centres the volume by Gaussian volume
weights. The later arithmetic shift is different for this mixed C/O fixture.

The local correction caches separate relative coordinates, uses the overlap
calculation's volume centre P as pivot, and includes P−RP in the translation
for replay of a rotation R. Identity scoring then yields 1 with zero shift.
The rigid fit returns every atom within 1e−4 Å and the fixed rotation replay
agrees with the integral.

## Verification and limits

Focused Maven runs with `-Dtest=ShapeAlignmentAuditTest,ShapeTest,ModelAuditTest`
exercise 21 tests on the pin. The eight new tests were also run against
unmodified snapshots `2d39ecf3` and `24c640de`. The latter includes the
thread-copy fix. Each isolated Java patch based on `24c640de` was checked
with its corresponding corrected regression and control. All four changes
were also checked together using the eight-case corrected overlay. The
overlay and patch branches are local review material. No reference data
or science defaults have been changed.

The cases do not establish global optimality, validate every gradient,
calibrate probabilities or establish general molecular similarity accuracy.
The flexible replay uses the same seed and supplies no independent samples.
The discrepancies require independent review.
