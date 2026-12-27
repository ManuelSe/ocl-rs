# Molecular geometry and local grid searches

GeometryCalculatorTest covers the PDB and flexophore GeometryCalculator
classes. LocalGridTest exercises the PDB MoleculeGrid, which derives its
initial extent from the PDB calculator. The PDB bond order code uses
angles and the flexophore structure code uses the centroid.

## Reference checks

- The angle at the middle atom is measured in radians. Opposite and
  perpendicular arms, trigonal 120° geometry and tetrahedral vectors with
  cosine −1/3 are compared in both endpoint orders through every overload.
  Zero for a zero-length arm records a convention for an undefined angle.
- Looking down the positive z axis, the signed angle from the positive
  x axis towards negative y is positive in this API. The terminal vectors
  are constructed from sine and cosine for 0° through 180° in 30° steps.
  Reversing all four atoms, translating the molecule and cycling its axes
  preserve the torsion. Reflection changes its sign. The two signs at π
  are equivalent. The absolute tolerance is 1e-12.
- The returned coordinates and bounding boxes are independent snapshots.
  The center is the arithmetic mean of all explicit atoms including H,
  without weighting by mass. An empty molecule yields two zero corners
  and a center with three NaN components. Translation mutates coordinates
  in place and invalidates CIP helpers. A copied vector, its inverse and
  unchanged identity serve as controls.
- For each atom, squared Cartesian distances are summed directly. The
  enforced radius includes equality. The candidate-only search may include
  extra indices. Atom queries exclude their own index while retaining a
  second atom at the same position. Three grid widths, six radii, queries
  outside the bounds and a rectangular box with reversed corners are
  checked. All 3,135 bins of a translated 15 × 11 × 19 grid round-trip
  through their lower Cartesian corners.
- The closest-neighbor candidate retains a strict cutoff and keeps the
  first equal minimum. Only positive radii are used for the scientific
  comparisons. The regression examples do not depend on boundary ties.
  Grid updates are tested with the original molecule and atom count,
  with every position inside the initially allocated grid. Queries using
  a different molecule or nondefault atom flags remain outside scope.

## Four observations awaiting review

| ID | Test | Unchanged result | Candidate |
| --- | --- | --- | --- |
| geometrycalc-001 | GeometryCalculatorTest.liveDisplacement | Passing an atom's own coordinates doubles the shift for every later atom. | Read the vector once and retain the coordinate setters. |
| geometrycalc-002 | GeometryCalculatorTest.doubleBounds | Initial float limits clip extrema at ±1e40 in both calculators. | Use double limits. This is solely a numerical range test, far beyond molecular dimensions. |
| molgrid-001 | LocalGridTest.cutoff | A squared separation is compared with a linear radius. At radius 2, an atom 1.5 away is missed. At radius 0.5, one 0.625 away is accepted. | Square the positive cutoff once. Preserve the prior no-match result for nonpositive values. |
| molgrid-002 | LocalGridTest.relocation | Moving across cells throws NullPointerException on a sparse grid. The inner loop advances its bound and uses the last index for both y and z. | Advance z, skip empty cells and remove the old index at the actual x, y and z. |

The retained relocation example deliberately uses a padded grid with an
empty first cell. The original occupied-cell path can spin until integer
overflow and leave stale entries. A first exploration took about ten
seconds. Subsequent occupied-cell checks used the relocation patch and
a seven-second limit per process.

## Verification

Across pin 8b796f0e, 2026.12.2 and 2026.12.3-SNAPSHOT at 4a80692d,
the 13 original tests passed. Each patch changed only its own challenge
and the combined corrections passed all 13 scientific expectations.
Reversing patch order gave identical sources. Each draft's Java example
ran on all three builds unchanged, with its isolated patch and with all
four patches. Focused pin coverage measured 8/8 branches in each
calculator and 58/64 in MoleculeGrid.

Supplemental checks with seed 174 moved subsets of 18 atoms on a fixed
rectangular grid over 256 batches. With the relocation fix active,
58,368 candidate and exact set comparisons per build and mode agreed with
rebuilt grids. Among 18,432 closest searches per build, 1,738 disagreed
with a direct strict-radius scan before the cutoff fix and none after it.
The combined patch also matched scalar translation for all source atoms
of molecules of sizes 1–16. Isolated and combined translation checks each
preserved 144 stereochemical identities per build across eight synthetic
inputs, including alkene, tetrahedral and isotopic examples.
