# Rigid fits, rotations and pose assignment

[AlignmentAuditTest](../validation/java/src/test/java/AlignmentAuditTest.java)
uses source-level synthetic geometry in Å, angles in radians and zero-based
atom pairs. Method names identify cases. Run `python3 scripts/project.py test-java`
after inventory integration. Absolute tolerance 1e−10 covers roundoff from
binary64 trigonometry, a 3×3 SVD and translation at scales below 15 Å.
Integer mappings and identities are exact. Degenerate optimal rotations
are assessed through residuals and invariants without choosing a specific
basis for the null space.

## Independent expectations

- **asymmetricRigidFit** uses synthetic alanine heavy atoms with asymmetric
  tetrahedral branches and a planar carboxyl group to within rounding.
  Each of 32 seeded trials permutes labels, cycles axes, rotates a plane
  and translates the coordinates. The supplied matching pairs admit zero
  RMSD. Exchanging two assignments gives a non-congruent set. The test
  also checks pair distances, the reference frame, determinant +1 and a
  coordinate-by-coordinate replay of the two translations and row-vector
  rotation returned by the fit.
- **reflectionAndScaleCannotBeFittedAway** uses a regular tetrahedron of
  radius √3 with centered second moment equal to the identity per vertex.
  For the mirrored tetrahedron the relative orthogonal map has determinant
  −1, with trace at most 1. The minimum mean squared residual is therefore
  6 − 2 = 4, attained by a reflection in a coordinate plane. Uniform
  expansion by 25% leaves RMSD √3/4 by the reverse triangle inequality.
  A translated or rotated planar triangle can still be fitted exactly.
- **fixedPoseSymmetryAssignment** checks the symmetry-corrected RMSD for
  six relabellings of a regular benzene ring with a small asymmetric
  perturbation. All six carbons have equivalent types. A brute-force
  enumeration of 720 assignments supplies the minimum for each pose.
  The 0.4 Å z offset remains in the score in both argument orders.
  This evaluates assignment in a fixed frame without superposition.
- **signedAxisAndSequenceRoundTrip** compares the action of z rotations
  against the Cartesian sine and cosine equations. Inverse rotations and
  a serialized rotation followed by translation are checked separately.
  **compositionControl** applies quarter turns and their inverses to
  multiple points. Multiplication by the identity on the right is exact
  within the stated precision.

## Pending findings

**alignment-001** · unmappedCentroid and mappedFitControl. With four
identical mapped tetrahedron vertices, adding an unmapped point at (5,0,0)
to either array raises mapped RMSD from 0 to 1 Å. The centroids include
all coordinates while the covariance uses only mapped pairs.
ChemPLP.getBestMetalFit uses partial mappings to ideal coordination sites.
The conformer constructor also maps heavy atoms only. A second case changes
the C–H distance in FC(Cl)Br by 10% while keeping the four heavy atoms
fixed. The residual is bounded below by the difference between the two
heavy-centroid offsets from the full centroids. Those offsets are each
one fifth of the hydrogen distance from the heavy centroid. Their
difference exceeds 0.02 Å. The first estimate using one fifth of the
C–H stretch ignored rotational freedom and was rejected. With mapped
centroids both examples admit zero residual. Empty maps are outside the
test scope and retain the original centering behavior in the proposed fix.

**alignment-002** · overwrittenQuaternion. Multiplication reads components
already replaced earlier in the operation. The identity times a z quarter
turn has squared norm 0.75. Squaring the same quarter turn in place gives
nearly zero norm. Two quarter turns about x and y should have quaternion
components (½,½,½,½) in the implemented Hamilton order. The pinned last
two components are √⅛. MCHelper uses this operation to compose a proposed
rotation with the current orientation.

**alignment-003** · oddHalfTurnsLost. The axis-angle constructor reduces
angles by multiples of π. The tests use a unit z axis and both signs of
3π/2 and 3π. The x and y components of the rotated unit x vector have
the opposite signs from the expected cosine and sine. Reduction by full
turns preserves the direction. No assumption about the sign of equivalent
quaternions is needed for this test.

## Evidence

All nine methods passed on the pin 8b796f0e9e24d0e216baf42419806ed62f863ccf
and snapshot 2d39ecf3a22dc46549cd3f963e3bfa919c16ac6c. Three tests require
the exact defect or its analytic bound and flag changes for review.
Each proposed repair was compiled separately against the snapshot and all
three together. All nine methods passed in each build with only the
corresponding defect assertions changed to require the expected geometry.
No scientific approval, validation of stochastic trajectories, or general
claim for ill-conditioned and arbitrarily large inputs is implied.
