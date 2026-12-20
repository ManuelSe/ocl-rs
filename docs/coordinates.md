# Cartesian coordinates

[CoordinateTest](../validation/java/src/test/java/CoordinateTest.java)
calls all 52 public methods and constructors declared on
[Coordinates](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Coordinates.java).
The other four public declarations are the class and its mutable x, y, z
fields. The inventory counts callable signatures. Field values are
checked directly. Run `python3 scripts/project.py test-java` after setup.

## Calculations and assumptions

All points are synthetic. Length has an arbitrary common unit, squared
distances use its square and angles use radians. Cartesian components
and angle comparisons allow 2e−13 absolute error for these bounded
operands, including round trips and cancellation after rotations.
This is a rounding allowance for a short binary64 calculation on values
below 40 in magnitude. Integer dot products, squared norms, counts,
text and flags are exact. No molecular coordinate tolerance is inferred.

| Methods | Independent constraint or comparison |
|---|---|
| Construction, set, arithmetic, dot and cross | (3, −4, 12) has length 13 and lies 14 units from (−1, 2, 0). The dot product is −11 and the cross product is (−24, −12, 2). Reverse order changes its sign. |
| Angle and cosine | Compare 16 directions on a unit circle to their generating angle and the perpendicular z axis. XY azimuth starts at +y and increases clockwise. The zero-vector returns are implementation sentinels. |
| Rotation | OCL uses row-vector multiplication. A positive z quarter-turn maps (2, −3, 5) to (−3, −2, 5). A third turn about the positive body diagonal cycles components. For 33 angles check length, projection and inverse. Reject two nonunit axes. |
| Dihedral and mirror | Keep the middle bond on +x and turn the last point around it by θ. The OCL signed torsion is −θ. Reverse the atom order to preserve it and reflect through z = 0 to negate it. Check 31 angles away from the branch cut. Reflect (2, 3, 4) through x + y + z = 1 by subtracting 16/3 from each coordinate. |
| Centers, bounds and interpolation | Average three points to (1, 2, 1). Compare component extrema, inclusive faces, three exterior points and six fractions including extrapolation. Empty barycenters contain NaN. A null array is rejected. |
| RMSD | With displacements of lengths 3 and 4 the result is √12.5 without fitting. The default uses the shorter array. Explicit prefix lengths 0 and 1 give 0 and 3. An overrun throws. |
| Comparison and formatting | Check strict L1 distance below 1e−6 separately from lexicographic ordering. Test decimal punctuation under US and German locales without changing the process default. |
| Random | Check only that 32 triples lie in the half-open cube [−1, 1)³. No seed, distribution or statistical inference. |

Check allocating and mutating overloads separately. Inspect the receiver
and operands after the operations, including self-subtraction. The zero
area reflection fallback returns a copy. The existing small-area cutoff
is scale dependent. Avoid extrapolating these results to near-degenerate
frames, extreme values or nonfinite input. Approximate equality is
unsuitable for grouping or deduplication. The suite leaves such choices
and the general error contract open for review.

## Reflection threshold

Use the origin, (1,0,0) and (0,y,h) with y = 1/8. Their normal
(0,−h,y) is also the point under test. Set z = sqrt(0.05 − y²).
Verify that y² + z² equals 0.05 in binary64. For h immediately below
z the pin returns a fresh copy of the point. At z and immediately
above, the image equals its negative. This records a scale-dependent
cutoff. The squared norm of this cross product scales as length⁴.
