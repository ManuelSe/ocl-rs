# Testing the vacant coordination site in 3HS4

The LINK records of [3HS4](https://www.rcsb.org/structure/3HS4)
place the bound AZM nitrogen at 1.94 Å from zinc A 301. The protein
neighbours are His 94 NE2, His 96 NE2 and His 119 ND1. To isolate
their geometry, ZincShellTest substitutes oxygen acceptors at those
three coordinates and probes the vacant site with a water oxygen.
Only the zinc atom is in the scoring set. The test measures the
METAL contribution of this artificial system. It cannot predict
the score of a sulfonamide in an assembled protein.

## Independent calculation

Use the rounded template coordinates from ChemPLP as model inputs.
Assign the three occupied positions to each ordered choice of vertices.
Keep the metal as a fourth correspondence. Subtract the two centroids
and solve the least-squares rotation by NumPy SVD, correcting the
last axis if the determinant would be negative. Translate back and
scale each free vertex to 2.2 Å from the metal. No OCL alignment or
scoring routine is used in the [calculation](../scripts/zinc_shell.py).

| Geometry | Assignments | Minimum RMSD in Å |
|---|---:|---:|
| Tetrahedral | 24 | 0.22083707 |
| Trigonal bipyramidal | 60 | 0.23661806 |
| Octahedral | 120 | 0.23124619 |

Even the worst minimum obtained by fixing one vertex of the
tetrahedron for the first neighbour is below 0.220855 Å. For all
12 tetrahedral assignments with RMSD below 0.3 Å the vacancy lies
within 0.268 Å of the native N1 coordinate. This is inside the 0.6 Å
plateau of MetalTerm. All three occupied points and twice the
metal-to-N1 vector miss the vacancy by more than 0.8 Å.
Expected scores are −6 at N1, zero at each control and −6 again
on return. The [results](../reports/zinc-shell.json) are rounded
to eight decimals for display. Thresholds use the original values.

All 72 checks passed in both assertion modes on each of three builds.
They cover all six receptor orders, a proper rotation plus translation
and a return to the initial pose after moving the probe. Moving the
model radius to 3.2 Å killed the test at the first native position.
The other [coordination cases](metal-coordination.md) retain their
own expectations and known discrepancies. Run the Java test with
the normal suite. With the comparison environment active, replay
the geometry using the following command.

```bash
python scripts/zinc_shell.py | cmp - reports/zinc-shell.json
```
