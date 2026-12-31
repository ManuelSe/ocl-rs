# PheSA and receptor image validation

OpenChemLib 2026.12.1, pin 8b796f0e9e24d0e216baf42419806ed62f863ccf.
Run `python3 scripts/project.py test-java` after setup and inventory.
[ShapeTest](../validation/java/src/test/java/ShapeTest.java) contains seven
tests. Method names identify source-level cases. Indices are zero-based,
distances in Å, overlaps in Å³ and scores dimensionless.

## Independent controls

- [Carbon pairs](../validation/shape/overlap.json) exercise the strict
  3.2 Å cutoff. Completing the square in the product of two radial Gaussians
  gives 8 (π/(2α))^(3/2) exp(−α d²/2). Model inputs are height 2√2 and
  α = 2.41798793102 / radius² from MolecularVolume, with radius 1.77
  in binary32 from VDWRadii. For the 0.01 exponential table spacing h,
  the linear interpolation error relative to the function is bounded by
  exp(h) h² / 8. Rounding up to 1.27e-5 allows binary64 roundoff and the
  decimal height constant. Zero and symmetry comparisons are exact.
- AtomicGaussian uses 13-bit quantization. Across a 1 Å span padded by
  1 ppm per end, one bin per component gives less than 2/8192 Å Euclidean
  error. Re-encoding can change bytes. Malformed counts must be rejected.
- Fixed Tanimoto poses use centered volumes, PP weight zero and no optimizer.
  EvaluableOverlap subtracts the fit centroid in place. A unit shift must
  lower the score and reversing roles and shift preserves it. Allow 1e-12
  absolute for short binary64 sums and ratios of order one.
- Methanol with explicit OH hydrogen supplies a donor and acceptor. The
  donor vector follows the O–H direction after rotating the hydrogen.
  DescriptorHandlerShape in single-base mode rejects planar ethanol.
- NegativeReceptorImage.calculate is exercised directly at default grid
  width 0.4 Å and extension 5 Å. A synthetic carbon shell on the boundary
  of a cube of side 8 Å at spacing 2 Å around one ligand carbon produces
  separated nonpolar sites. Moving it 30 Å away removes them. Repeat
  encoding must agree for the same input and internal ray seed 12345.
  NegativeReceptorImageCreator.create additionally rotates copies into
  the ligand principal frame and uses 4 Å extension. See also the [inverse transform](../validation/java/src/test/java/ReceptorGridTest.java)
  and [synthetic polar sites](polar-image.md). Additional
  real binding sites, flexible optimization and docking
  performance remain unvalidated. No alternate pocket image was added.

## Pinned discrepancies after upstream merges

[PRs 192 and 193](upstream-review.md) merged upstream. The tests retain the pinned behavior.

**shape-001**. In emptyPointIdentityDiscrepancy, the positive self overlap
of two coincident carbon volumes gives Tanimoto 1 analytically. With an
empty reference point list, PheSAAlignment.findAlignment returns four
zeros. The PP correction divides point count by weight sum (0/0). Even
zero PP weight times NaN prevents updating the maximum. With one donor on
one side, the overall score is 1 or 0 depending on which side is empty.

**shape-002**. In simplePointDecodeDiscrepancy, direct
SimplePharmacophorePoint.decode preserves the donor at (1,0,0).
ShapeVolume.decode routes through PharmacophorePointFactory and fromString.
The private constructor discards the static decoder result. The center is
null and reading functionality or re-encoding throws NullPointerException.

Both cases intentionally flag unexpected fixes. Neither has been accepted.
See the [master replay](upstream-review.md) and encodedVolumeAndFixedPose
for controls. No golden outputs or scientific exceptions are promoted.
