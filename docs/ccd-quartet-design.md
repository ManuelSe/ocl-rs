# MMFF94 on four atoms

Use the [CCD tree panel](vdw-grid.md) with the same ordering and
missing-coordinate policy. Require every simple three-bond path with
any absolute Fourier coefficient above 0.001. Compare MMFF94 RDKit
2025.09.3 coefficients within 2e−11. For each center with three
neighbors expect three out-of-plane terms, assigning each neighbor
as the out-of-plane point once. Missing reference coefficients have
weight zero. Check every coefficient before evaluating energies.

For torsions project the outer bond vectors onto the plane normal to
the central bond. With c the cosine between their projections use
half the sum of V1(1+c), 2V2(1−c²) and V3(1+4c³−3c).
For out-of-plane use half 143.9325 times the coefficient times
the squared angle in radians from the neighboring plane. Differentiate
both expressions by back-propagating through normalization and
projection. Verify separately with Cartesian finite differences.

Compare full energy, energy with H contributions suppressed and each
Cartesian derivative within 2e−10 times the larger of one and the
sum of absolute contributions. Reject singular active sites and
nonfinite fields. Preserve discrepancies on the pin, including
[force-019](mmff-constraint-geometry.md) on filtered torsions and
[force-004](torsion-parameters.md) near planar angles. Require
independent agreement on the cumulative candidate. Check pin and
current master separately. Do not take candidate results as truth.
