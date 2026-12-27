# PheSA pharmacophore triangle alignment

[PharmacophoreTriangleTest](../validation/java/src/test/java/PharmacophoreTriangleTest.java)
covers the triangle constructor, creator, matcher overloads, lazy frame,
edge lengths, feature hash, score and transformation. Run
`python3 scripts/project.py test-java` after setup. The reference pin is
8b796f0e. The three triangle classes are byte-identical in release
2026.12.2 and the comparison snapshot 4a80692d.

[PheSAAlignmentOptimizer](../upstream/openchemlib/src/main/java/com/actelion/research/chem/alignment3d/PheSAAlignmentOptimizer.java)
uses triangles by default and ranks matches before optimizing them.
Both the pose and its ranking matter. Shape docking disables directionality.
These are tests of starting geometries and their scores. Changes in final
poses, screening performance and ranking on biological targets remain open.
Distances below are in Å.

## Geometric controls

The three ordered points (2,0,0), (0,3,0), (−2,−3,0) have zero mean
and scalene edges √13, 5 and √40. In all six permutations the creator
recovers that order for three equal features. Separate cases exercise
two equal labels at either end and three different labels. The creator
sorts by functionality before constructing triangles. Negative, positive
and aromatic ring indices 2, 3 and 6 encode hash 632. A hash mismatch
must reject equal geometry. Tied edge permutations are outside this panel.

The minimum side is inclusive at 2.5. A point 0.009 from an earlier point
is skipped. Matching requires **each** absolute edge difference below
2.0, even though the comment in the matcher mentions 2.5. Increasing
the symmetric y coordinates from ±3 to ±4 gives score 2/3 but fails
the strict edge filter. At ±3.999 the filter admits the pair.

Uniform dilation by s in the same centred frame moves the three points
by (s − 1) times 2, 3 and √13. Below a displacement of 2 per point the
score is 1 − (s − 1)(5 + √13)/6. Factors 1.27 and 1.28 straddle the
0.6 positional acceptance threshold. The default directional threshold
is 0.3. Three aligned unit directions contribute 3 × 0.33333 = 0.99999
under the current weighting. Tests preserve this convention. They check
both conformer IDs, a repeated match and uninitialized frame getters.
Short analytic sums, coordinates and edge distances allow 1e−12 absolute
roundoff. The 100,000 Å translation stress case allows 2e−11 for
subtraction near that magnitude.

## Independent observations and proposals

### pptriangle-001 · Rotation order

In the row-vector convention a fit point p enters the shared frame as
pF. Mapping back to the reference gives pF Rᵀ. The pin applies pRᵀ F.
For the reference rotated about x and fit about z, both by 90°, the first
fit point (0,2,0) lands at (0,0,2) despite a perfect positional score.
The target is (2,0,0). Reverse the two factors in the local matrix product.
The direction vectors and molecular-centre offset use this same product.

The oracle generates 24 proper rotations from six permutations of xyz
and four sign assignments per permutation, each with determinant +1.
Expected coordinates are signed components of the original triangle.
For the pin's observation apply the reference permutation followed by
the inverse fit permutation. No OCL matrix product supplies the expectation.
The same comparison is repeated with 144 pairs of x and z rotations
in 30° steps using scalar sine and cosine. Three O–H donors point along
the transformed normal. Their hydrogen positions define the triangle.

| Pairs of signed frames | Pin | Proposed |
| --- | ---: | ---: |
| Commuting overlays correct | 120 | 120 |
| Noncommuting overlays correct | 0 | 456 |
| Accepted directional matches | 176 | 576 |

A further non-directional feature control isolates the molecular offset
factor with aligned dummy vectors. The pin rotates two unit offsets to
orthogonal directions, giving exp(−0.25) exp(−2 × 0.125) = exp(−0.5).
The expected aligned factor is 1. The separate 0.99999 feature weight
is retained in each case.

### pptriangle-002 · Translation

Multiplying the coordinate sum by 0.33333 leaves 0.00001 times the
translation behind. A 30 Å translation along x gives residual 0.0003
and positional score 0.99985. The opposite translation changes the sign
of the error. At a 100,000 Å artificial offset the score falls to 0.5
and a valid candidate is rejected. Use 1/3 in binary64 for the mean.
When either molecular offset has zero length, its angular coefficient
1 − exp(−0.25√(ra rb)) is zero, so the corresponding vector need not
be normalized. The finite separation penalty is still applied.

### pptriangle-003 · Zero area

Three collinear centres at x = 1, 4 and 8 pass all side checks. The cross
product for the frame vanishes. Two warnings from `Coordinates.unitC`
are expected on the pin. Its fallback x axis gives three parallel frame
columns up to sign. The pin returns score 1 for a self-match and maps a
3 Å segment to 3√3 Å. With only the rotation-order change, this singular
case would instead give 9 Å. Neither result is a rigid transformation.

The proposed policy rejects an undefined frame by returning score zero
without appending operations when either original squared cross product
vanishes. That choice requires maintainer review. No new angle tolerance
is introduced. Moving the middle point by 0.00001 Å off the line retains
its perfect self-match. Near-degenerate numerical conditioning, underflow
and the best possible alignment of linear features remain separate issues.

### pptriangle-004 · Candidate count and compatibility

Commit 161d351d introduced `MAX_TRIANGLES = 1000` for pruning. The check
is performed only when the first vertex changes. With points
(3i, i²/8, 0) all pairs meet the distance requirement. Each first vertex
adds the number of unordered pairs among the remaining vertices.
For 20 points, C(20,3) − C(10,3) = 1,020 at the first completed batch
over the limit. With 65 points even the first batch gives C(64,2) = 2,016.

| Points | Pin | Strict prefix proposal |
| ---: | ---: | ---: |
| 19 | 969 | 969 |
| 20 | 1,020 | 1,000 |
| 21 | 1,044 | 1,000 |
| 46 | 1,936 | 1,000 |
| 65 | 2,016 | 1,000 |

Every retained triple is checked against independently enumerated
distances. A strict prefix changes the search space. For the 20-point
case, using points 9, 18 and 19 as the query gives eight matches with
an exact one on the pin. After enforcing the limit seven remain and
the best raw triangle score drops to about 0.875. The proposer interprets
the named maximum as a hard bound. The choice between that bound and
retaining complete final groups needs upstream confirmation.

## Validation

For each of the three builds, the recorded assertions passed 6/6.
With only the corrected assertions, two controls passed and the four
discrepancy methods failed. Each isolated Java 8 overlay removed only
its own failure. Together the overlays passed 6/6. Each fenced Java
example was compiled with `javac --release 8` and run on all three
parents, the isolated change and all four together.

A further 95 existing tests covered the alignment, shape, flexible search,
transformation, model and volume APIs on the pin. Each isolated change
passed all 95. Including this panel, the parent and corrected replay
passed 101/101 each. A combined run also passed 101/101 with the earlier
pharmacophore point, shape and volume Gaussian candidates from waves
89 and 164 and their corresponding corrected tests. No upstream
source or accepted outputs were modified.
