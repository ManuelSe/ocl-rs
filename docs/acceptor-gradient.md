# Carbonyl acceptor directions

`AcceptorGradientTest` separates the forward geometry from `AcceptorPoint.getDirectionalityDerivativeCartesian`. For the public derivative, the equation in its comment specifies a dot product despite a reference to a cross product in the prose. The comparison vector is held fixed and the existing additive scale is `sim/3`. The numerical probes use positive dot products above 0.4, where differentiating the weighted PheSA similarity gives the same answer. Reversing the comparison vector tests the signed dot product only. No clipping convention is inferred for negative similarities.

The former call in `EvaluableFlexibleOverlap` was removed in `148e9614`. No active in-tree caller was found on the pin or comparison snapshot. The discrepancy affects direct callers. No change to current docking or optimization results is claimed.

## Independent geometry

Write A for oxygen, B for the carbonyl carbon and C for the neighbouring atom. Let r = A − B, q = C − B, L = |r|, H = |r × q|, e = r/L, n = (r × q)/H and t = n × e. With the row-vector rotation used here the two directions are (e − s t)/√2 for s = +1 and −1. The unit vector t points along the projection of q perpendicular to e. Changing q within the same plane cannot tilt t, so moving C along its bond gives zero.

For B at the origin, A = (1.25,0,0), C = (0,1.5,0), comparison (1,0,1) and sim = 3, a small movement of A along y turns both in-plane axes by the displacement divided by 1.25. A movement of A along z tilts e only. A movement of C along z tilts t by the displacement divided by 1.5. Thus with K = 1/√2 the partials are

- A gives (0, sK/1.25, K/1.25).
- C gives (0, 0, −sK/1.5).
- B balances the other two by translation invariance.

Both signs are checked against central differences of the actual forward direction. A second panel uses seed 180 and 96 nondegenerate spatial frames with independently varied bond lengths, projections, heights and origins. The two step sizes 10⁻⁵ and 5 × 10⁻⁶ cover 3,456 Cartesian comparisons across both directions, plus an unrelated atom. Absolute tolerances of 2 × 10⁻¹⁰ on the simple plane and 3 × 10⁻⁹ on spatial frames allow for second-order truncation and subtraction error divided by the step. Other controls check accumulation, unmodified coordinate input, inverse scaling under uniform dilation plus translation, alignment to the same direction and the unchanged one-, two- and three-neighbour conventions outside this branch. Those conventions are observations only.

## phesamath-003

The unchanged carbonyl branch ignores the comparison vector and omits normalization terms. Each of the 192 direction cases has an error above 10⁻⁴ in at least one component. For the positive sign in the plane, the C y partial is −1.411467. Correcting the rotation helper alone in phesamath-001 changes it to −1.104854. The isolated proposal differentiates the normalized frame, giving zero with or without that helper correction. For zero length or zero area in binary64 no unique direction exists and the proposal leaves the destination unchanged. No tolerance cutoff is added. Near-collinear conditioning and extreme lengths remain outside the tested domain.

An additional local replay used `SmilesParser` on `CC(=O)C`, ensured CIP helpers and assigned coordinates (−0.7,1.2,0), (0,0,0), (1.2,0,0), (−0.7,−1.2,0) in atom order. For both acceptors returned by `new MolecularVolume(m).getPPGaussians()`, each displacement was passed to the point's `updateCoordinates` before evaluating `0.75 * g.getSimilarity(g, new Coordinates(0.8,0,0.6))`. All twelve central differences at both steps were compared with the public derivative at the original coordinates and sim = 0.75. The score remained 0.6414213562373096. The largest absolute errors for the two directions decreased from 1.124866 and 0.771312 to below 2.5 × 10⁻¹¹ on each build.

## Verification

JUnit Console with assertions enabled and `--select-class AcceptorGradientTest` gave the same results on 8b796f0e, 2026.12.2 and 4a80692d. The pinned assertions passed 4/4. Corrected assertions failed only `planarControl` and `cartesianDifferences` on the original and helper-only builds. The isolated fix and helper plus fix passed 4/4. The Java 8 example in the local draft printed the three planar results above on all builds.

A related pin replay passed 119/119 on the original, isolated proposal and combined phesamath-001 through 003 with the #242 prerequisite for 002. The corrected replay changes only the linked scalar assertion in `ShapePoseTest.rotationAndAxisDerivative` at line 155 relative to the corresponding 179 replay. Retaining the previous assertion yielded exactly that failure in 11 focused tests on each proposed build. The original observations remain in the repository. The local draft awaits review.
