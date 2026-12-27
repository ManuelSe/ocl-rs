# Signed volume spheres in PheSA

[VolumeGaussianTest](../validation/java/src/test/java/VolumeGaussianTest.java)
exercises inclusion and exclusion spheres on small synthetic carbon
geometries. Run `python3 scripts/project.py test-java` after setup. The
sphere coordinates are in Å and overlaps in Å³. These geometries isolate
the geometric model and carry no assumption of equilibrium bond lengths.

## Independent expectations

For a reference position **r** and shift **s**, the sphere is centred at
**r** + **s**. Translating the reference leaves the shift unchanged.
A common rotation turns both vectors. After a conformer update the new
anchor comes from the same mapped atom and the stored displacement is
retained. Reversing the two atom IDs tests the selection of that atom.

Take two carbon centres at (0,0,0) and (0,2,0) and a carbon sphere at
(2,1,0). Write its sign as k = +1 or −1. Each has the same absolute
volume 4πr³/3 for r = 1.77 in binary32. The signed centroid is
(2k/(2+k),1,0). The matrix returned by `getCovarianceMatrix` contains
raw second moments in the current frame. Its xy block is
[[4k,2k],[2k,4+k]] divided by 2+k. The denominator stays positive for
both signs. A zero signed volume is outside this panel.

For a probe at squared distance d², integrating two equal radial carbon
Gaussians gives 8(π/(2α))^(3/2) exp(−αd²/2), with
α = 2.41798793102 / r². Apply the 3.2 Å cutoff to each pair before
summing. Check the signed contribution independently of the nonnegative
total. A negative total is clipped even when the returned exclusion
contribution is nonzero. Use the [interpolation bound](shape.md)
of 1.27e−5 times the sum of absolute contributions, including in the
presence of cancellation. Exact zero is required outside the cutoff.

The 13-bit vector encodings have spans of 2 Å for the shift and 4 Å for
the reference. One bin per component plus endpoint padding gives Euclidean
bounds of 0.0005 Å and 0.001 Å respectively. Full decoding uses the
supplied molecule for the anchor. Coordinate-only decoding must use the
encoded reference and shift on top of the template's topology. Both
vectors differ between the template and the saved pose.

## Four independent discrepancies

The sources of `VolumeGaussian` and `MolecularVolume` are byte-identical
on the 8b796f0e pin, release 2026.12.2 and snapshot 4a80692d.
All four changes are local review candidates. Each example starts with
an anchor at (1,0,0) and a shift of (2,1,0).

| ID and test | Observed | Independent expectation and proposed scope |
| --- | --- | --- |
| volumegaussian-001 · coordinateUpdates | Moving atom 0 to x = 4 by array leaves reference x = 1 and puts the centre at (4,0,0). | Copy the new anchor and add the shift, giving (6,1,0). Both direct molecule and conformer overloads already do this. MolecularVolume calls the array overload for both updates and for a copy with a conformer. |
| volumegaussian-002 · settersAndCoordinateDecoding | After replacing the reference then the shift the centre stays at x = 3. Decoding a distinct pose likewise retains the template centre. | Recompute the centre on each setter. A reference x of 4 followed by a shift x of 1 gives successive centres 6 and 5. The encoded records stay unchanged. |
| volumegaussian-003 · independentCopies | Translating the copy by 3 moves the original to x = 6. The copy loses its custom height 4.5. | Use the existing Gaussian3D copy constructor as AtomicGaussian does. Original x remains 3 and the copy retains height, weight and role. |
| volumegaussian-004 · rigidTransform | A translation by 3 followed by a zero shift edit moves the centre from 6 back to 3. | Transform the reference together with the centre. Preserve the displacement on translation and take the transformed difference otherwise. Update both vectors on canonical half-turns and avoid a second shift rotation in the direct path. |

In 004 a sphere is processed before its atomic centre because both may
initially refer to the same coordinate object. Translation, a quarter
turn, scaling and a shared anchor are covered. Mutable vectors returned
by getters can still be changed without a setter. Arbitrary external
mutation, null vectors, aliased inputs during centring, custom stateful
transformations and extremely large coordinate offsets are outside
these candidates. No weight convention or self-overlap formula changes.

## Principal axes and replay

The two orientation paths share an asymmetric four-carbon example. The
signed centroid before translation is (2.6,1.8,3.6). Verify the transformed
sphere against its actual atom and the rotated displacement within 1e−12 Å.
For each path, also generate 512 five-carbon clouds in atom and xyz order
using Java Random(164).nextGaussian(), alternating exclusion and inclusion,
with a shift of (0.5,0.7,0.9) on atom 0. The displacement has length
√1.55 Å. The direct path must preserve the five atom-to-sphere distances
and give a zero centroid within 1e−10 Å. This checks the actual movement
independently of any axis sign chosen by the decomposition.

A supplemental replay compared the returned rotation applied to the
original centred sphere against its actual final coordinates. With the
four changes, all 512 anchors per path followed the intended atom.
On the pin, nine direct rotations still disagreed with the actual pose,
and nine conformer-based orientations had a residual centroid because the
shift is turned using that returned rotation. This is the known final
half-turn problem [shape-007](pharmacophore-vectors.md). Adding just
that correction resolved all 1,024 comparisons on each build. The pin's
direct path took zero, one, three and five corrective half-turns in
125, 98, 159 and 130 cases respectively.

## Verification

Compiled isolated overlays with `javac --release 8` and ran JUnit with
assertions enabled. Each unchanged build passed 6/6 recorded tests.
With the corrected expectations, each unchanged build passed the two
controls and failed exactly the four discrepancy methods. Each isolated
change removed only its own failure and all four together passed 6/6.
The four Java examples were separately compiled and run on each parent,
its individual correction and the four combined corrections.

A broader pin replay included 83 existing alignment, transformation,
pharmacophore and shape tests. All passed with each isolated change.
The parent and the four changes together passed 89/89 with the respective
six tests. The combined set with the earlier wave 89 shape and point
proposals also passed 89/89. Adding the wave 92 flexible derivatives to
wave 89 yielded 88/89 both with and without these four volume changes.
The same `ShapeAlignmentAuditTest.flexibleTorsionControl` terminal-distance
threshold of 3.7 Å failed in both runs. That separate optimizer trajectory
remains open and the existing assertion is unchanged.
