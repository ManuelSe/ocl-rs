# MMFF vector geometry

[VectorGeometryAuditTest](../validation/java/src/test/java/VectorGeometryAuditTest.java)
exercises all 24 public constructors and methods of
[Vector3](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/Vector3.java)
on pin `8b796f0e9e24d0e216baf42419806ed62f863ccf`. Run
`python3 scripts/project.py test-java` after integration. The six tests
include two discrepancy witnesses. Neither observation is an accepted
scientific expectation for a port.

## Independent checks

- Write two vectors at nonzero atom offsets, preserve sentinels and read
  both the array and molecular forms via ExtendedMolecule and MMFFMolecule.
  The displacement (−4, 3, −12) has length 13. Check bounds, copying and
  three-decimal output separately from approximate equality.
- Enumerate all 125 integer triples with components from −2 to 2 and
  all 15,625 ordered pairs. Squared lengths, dot products and the Gram
  determinant D = (a·a)(b·b) − (a·b)² are small exact integers. Verify
  squared distance by polarization, squared cross-product length by D,
  orthogonality and antisymmetry. Check handedness on the basis axes.
- For the 15,024 pairs with D positive use atan2(√D, a·b) for the
  independent angle in radians. Compare to 1e−14 radians and the cosine
  to 1e−15 absolute, allowing rounding through norms and inverse cosine.
  Compare norms against nested hypot to 1e−15 and normalized lengths
  against one to 4e−16. For the 249 pairs involving a zero vector require
  NaN angles and cosines. Zero normalizes to zero. The 352 remaining
  pairs are collinear and receive the algebra checks. Separate angle
  controls cover axial, diagonal and tetrahedral cases.

## force-005 · Inverse trigonometric domains

For v = (1,1,1) the squared length is 3. The product of two rounded
square roots of 3 is slightly below 3. The computed cosine for v and −v
is −1.0000000000000002. The expected angle is π, while the pin returns
NaN. The opposite and parallel cases fail symmetrically. Axis-aligned
controls work.

This reaches a physical energy term. The central sp carbon of C–C≡N
is linear. Its angle energy is proportional to 1 + cos θ, hence zero
at π regardless of the force constant. Putting the center at the origin
and neighbors at ±v gives NaN instead. The same positions also expose a
stretch-bend gradient issue on propane. For the out-of-plane term on
acetamide, (0,1,1) × (1,0,2) = (2,1,−1). A third bond along that
normal gives a normalized dot product just above one and a NaN energy.
These are synthetic isolated term tests. They do not establish a unique
gradient at a nondifferentiable angular endpoint.

The candidate limits Vector3.cosAngle and the direct normalized dot
products in StretchBend and OutOfPlane to [−1, 1]. Angle uses cosAngle.
Raw dot products and zero-vector NaNs remain unchanged. Extreme values
that overflow or underflow the length calculation are outside this panel.

## force-006 · Equality and proximity

With x components 0, 1/128 and 2/128 and both other components zero,
adjacent pairs satisfy the documented per-coordinate tolerance of 0.01.
The outer pair fails it. This violates transitivity. Hashes use the exact
components, so the middle vector can be missed by a set containing the
first. Even +0 and −0 compare equal with different hashes. Changing the
hash alone cannot restore transitivity.

**Compatibility decision pending.** The proposed change moves the
existing proximity comparison to isCloseTo(Vector3). Exact equality
uses Double.compare consistently with the existing hash, distinguishing
signed zeros and treating NaNs alike. Callers relying on tolerant equals
would need to migrate. No such use was found in the pinned MMFF code.
External use remains unknown.

## Verification and limits

The pin and combined candidate builds each passed six tests twice with
assertions enabled, also at 8172df5a. Each isolated patch passed its
corrected witness and associated control. The corrected tests failed
only the two witnesses against the unpatched JAR. Additional candidate
checks covered the tolerance boundary, null, signed zero and both nearby
pairs with isCloseTo. Both draft Java reproducers were compiled for Java
8 and run before and after the fixes.

Repeat the [540-case minimization sweep](torsion-sweep.md) with only
the candidate classes ahead of the pinned JAR, leaving force-004 unchanged.
The equality change alone preserved every TSV row byte for byte. The
angle correction alone and both changes together produced identical
records. Every minimization reported success. Relative to the pin, 23
final energies and coordinate arrays changed, with maximum absolute energy
difference 1.925e−9 kcal/mol and maximum aligned all-atom RMSD 3.692e−6 Å.
Three runs used one fewer gradient evaluation each. The initial raw
gradients matched exactly. The existing near-planarity gradient discrepancy
remained observable.
