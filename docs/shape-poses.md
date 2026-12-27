# PheSA rotation and pose records

[ShapePoseTest](../validation/java/src/test/java/ShapePoseTest.java) contains
seven tests. Run `python3 scripts/project.py test-java` after setup. The
pin is 8b796f0e. Release 2026.12.2 and snapshot 4a80692d are independent
build comparisons. Both proposed changes are under local review.

## phesamath-001 · Rodrigues rotation and axis derivatives

[MathHelper](../upstream/openchemlib/src/main/java/com/actelion/research/chem/phesaflex/MathHelper.java)
receives an axis u and angle θ in radians. Write K(u)v = u × v,
c = cos θ and s = sin θ. The expected matrix and derivative are

* R = cI + (1 − c)u uᵀ + sK(u)
* ∂R/∂uₖ = (1 − c)(eₖuᵀ + ueₖᵀ) + sK(eₖ)

The derivative here is with respect to a raw Cartesian component of
the axis. When the axis itself is obtained by normalizing a vector,
the derivative of that normalization is a separate step.

Verify three coordinate axes and (2,−3,6)/7. The twelve angles include
both signs of 0.25, π/4, 1, π/2 and π, plus zero and 2π. A separate
right-handed rotation of (2,−1,4) checks the row-vector convention of
`PheSAAlignment.getRotationMatrix`. The expected MathHelper matrix is
its transpose. Acting on row vectors with that transpose agrees with
`Coordinates.rotateC(axis,theta)`. The candidate retains the sign
convention. Ordinary and inverse matrix products must give the identity
for opposite rotations and a matrix times its transpose, respectively.

Both helper methods use asin θ for the skew term. The pin's finite
values and NaN entries are checked separately from the mathematical
expectation. At π/4 about z, entry [1][0] is 0.903339 instead of
0.707107. At π/2 that entry and its z derivative are NaN instead of 1.
The proposal replaces both inverse sines. Changing only one would leave
the derivative inconsistent with the matrix.

Each of 27 components has central differences at h = 2⁻¹⁴ and 2⁻¹⁷,
using unnormalized perturbed axes. The matrix is quadratic in u, so the
central difference has no analytic truncation term. Allow 2e−10 absolute
for binary64 subtraction at the smaller step, 1e−14 for direct formulae
and 1e−12 for products. The 1,512 finite checks on the pin include the
same incorrect skew term on both sides. The independent Rodrigues test
detects that common error. Both corrected routines pass all 2,592
finite differences, including the larger angles.

**Remaining Cartesian derivative issue.** The sole production call to
both helpers is in `AcceptorPoint.getDirectionalityDerivativeCartesian`
for an sp² oxygen. The former caller of that method in
`EvaluableFlexibleOverlap` was removed in 148e9614. A carbonyl probe
places oxygen at (1,0,0), the carbonyl carbon at the origin and the
next carbon at (0,1,0). Moving the latter along y by ±1e−5 keeps the
plane normal and both forward directions unchanged. The x projection
thus has zero derivative. With di = (1,0,0) and sim = 3 the legacy
Cartesian entry for the first acceptor changes from −asin(π/4) to
−sin(π/4). Neither is zero. The code combines coordinate directions
and omits parts of the chain rule. This is recorded as an unresolved
downstream discrepancy. The proposal covers only the rotation and its
raw axis partials. No Cartesian gradient or optimizer is certified here.

## phesamath-002 · Quaternion scaling

The molecule and conformer quaternion overloads of
[PheSAAlignment.rotateMol](../upstream/openchemlib/src/main/java/com/actelion/research/chem/phesa/PheSAAlignment.java)
still use the calculation described in
[transform-003](transform-panel.md). For q = (w,u), n = w² + u·u,
point p and translation t, the quaternion product predicts

    t + ((n − 2 u·u)p + 2(u·p)u + 2w(u × p)) / n

The pin and both comparison builds use 1 in place of the first n.
With zero translation, (2,0,0,0) sends (4,0,0) to (1,0,0). A rotation
must preserve the original point for this scalar quaternion.

Use the existing `TransformationSequence(Quaternion)` constructor and
then apply the supplied translation. Keep traversal over the conformer
coordinate count and the molecule's full atom count. An O–H segment
exercises both, including hydrogen coordinates and a nonzero translation.
Check three exact unit cases, 18 scaled and signed examples and 1,024
dyadic quaternions from Java Random(179) against the product formula.
Inputs must remain unchanged. The corpus uses ordinary finite norms
and a 1e−12 absolute tolerance. A separate panel preserves existing
results for zero, squared-norm underflow and overflow, NaN and infinity.
These degenerate inputs still do not define useful rotations. Matrix
overloads, translation and a centred, perfectly superposable alignment
are independent controls.

**Backport prerequisite.** Release 2026.12.2 and snapshot 4a80692d
already have [PR 242](https://github.com/Actelion/openchemlib/pull/242).
The pin predates it. To test the backport, replace only the quaternion
constructor of TransformationSequence in an isolated overlay with the
merged constructor. Use the corresponding `nonUnitRotor` hunk of
[the existing comparison expectations](../validation/deviations/expectations.patch).
Without this prerequisite the second proposal alone still prints 1.0
in the scalar example. With it the example prints 4.0.

## Pose and binary controls

The PheSAResult record has seven semicolon-separated fields. Check the
two molecular identities, their absolute poses, the similarity, the four
contributions and the input identity. The last field is deliberately
assigned a different graph as a sentinel. No input pose is expected
from that field. Verify the ordering comparison, default contributions,
signed zero and rejection of malformed score Base64.

The two pose fixtures have a tetrahedral carbon and distinct F, Cl, Br
and I ligands. One is carbon-13 and is rigidly transformed. Compare
atoms by element after canonical reordering, preserve mass and canonical
identity, and check all four √3 Å bonds. At 16-bit resolution the
individual displacement grid is 1/32767 Å and the average bond length
has relative rounding below 5.81e−5. Allow 0.0004 Å on bonds including
rescaling. At these positions the nonlinear absolute shift code spans
at most 0.0627 mean bond lengths per bin. Its half-bin error plus
scale and displacement rounding gives a component bound of 0.056 Å.

Independently form big-endian integer and binary64 bytes with shifts.
Compare raw bits for signed zero, a subnormal, infinity and a quiet NaN
payload. Incomplete array tails are ignored. Incomplete scalar reads
throw BufferUnderflowException. These observations characterize the
current codec without prescribing a stricter input format.

## Verification

Compiled the changed classes and fenced examples with `javac --release 8`.
Each parent passed 7/7 recorded methods. The corrected assertions on
unchanged builds failed only the two discrepancies. Each isolated
correction removed its own failure and together they passed 7/7, with
the pin prerequisite described above. Both examples were run on all
three parents, isolated changes and combined changes.

A pin replay with 108 existing shape, alignment and transformation tests
passed all 108 for each isolated proposal. Including this panel, the
unchanged and corrected runs passed 115/115 each. With both proposals
but without PR 242 on the pin, exactly `scaledQuaternions` failed
and 114/115 passed. No upstream source or accepted reference was edited.
