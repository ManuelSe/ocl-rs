# Torsion endpoints and shared atom roles

[TorsionSeamTest](../validation/java/src/test/java/TorsionSeamTest.java)
extends the [restraint](harmonic-restraints.md) and
[statistical strain](empirical-strain.md) controls. It runs on both the
original and combined sources.

## Zero degrees

A restraint centered on 0° with a 10° allowance has zero energy and
gradient at both signed zeros and ±10⁻⁷ radians. The statistical model
has different behavior at the seam.
[StatisticalTorsionPotential](../upstream/openchemlib/src/main/java/com/actelion/research/chem/conf/torsionstrain/StatisticalTorsionPotential.java)
fits a smoothing spline at 72 bin centers from 2.5° through 357.5°.
[FastSpline](../upstream/openchemlib/src/main/java/com/actelion/research/util/FastSpline.java)
extends the endpoint polynomials separately. The fitted function imposes
no periodic boundary condition. The following are direct Java spline
observations, rounded for display.

| Heavy atom graph | Value at 0° | Value at 360° | Slope at 0° | Slope at 360° |
| --- | ---: | ---: | ---: | ---: |
| CCCC | 6.551918 | 6.361419 | −0.122336 | 0.386579 |
| CC(C)CC | 4.512828 | 5.116483 | −0.251794 | 1.427660 |
| CC(C)C(C)C | 6.551940 | 6.359833 | −0.122339 | 0.385607 |

For each segment, central differences at a step of 10⁻⁵ degrees agree
with the per-degree derivative to 10⁻⁸. These are derivatives of the
extrapolated polynomials. A crossing through 0° after wrapping is
discontinuous. The angular conversion correction in force-015 preserves
the fitted curve. Periodic fitting would require a separate modeling
decision and validation of its effect on other angles.

## Shared virtual sites

In the two-neighbor construction, a rear atom common to the two
adjacent centers implies a three-membered ring.
[BondRotationHelper](../upstream/openchemlib/src/main/java/com/actelion/research/chem/conf/BondRotationHelper.java)
requests exclusion of ring bonds. Across three small-ring examples,
all 13 tested three-membered bonds also lack an assigned torsion ID.
A synthetic helper test nevertheless assigns a rear index to both ends
of a positive quarter turn. The expected rear derivative is the sum of
the two negative terminal derivatives, independent of rear order.

The revised force-015 candidate differentiates the four points before
mapping each virtual position V = 3C − A − B to its three real sites.
This avoids reading an already combined gradient back as a single
terminal contribution. No further changes were needed to force-013,
force-014 or force-016.

A scratch stress test on `C1C(C)C1C` supplied indices (−1, 1, 3, −1)
and the acyclic `CC(C)C(C)C` torsion ID solely to exercise overlapping
roles. It has no chemical parameter assignment claim. Twenty sets of
successive Java Gaussian xyz draws from seed 80 yielded 300 Cartesian
differences at 10⁻⁶ Å. Each combined build passed the scaled 10⁻⁶
criterion from the previous sweep. The largest scaled error was below
7 × 10⁻⁹. The earlier 6,600-component sweep also passed unchanged.

The four additional tests passed twice on pin `8b796f0e` and once on
release 2026.12.2 and snapshot `4a80692d`, including combined overlays
for force-013 through force-016. Run `python3 scripts/project.py test-java`
after integration.
