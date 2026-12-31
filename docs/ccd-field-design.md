# Whole-field development protocol

Reuse the two atom orders of the [pair](vdw-grid.md) and
[four-site](ccd-quartet.md) checks. Require all stored coordinates to
be preserved. Omit entire fields if coordinates are missing. Use all
seven MMFF94 terms first at defaults and then with a 4 Å cutoff,
distance dielectric and dielectric constant 2. Compare public energy
with and without hydrogen terms and the full gradient, retrieving its
scale through updateGradient. Check successive gradient additions and
energy accessors and the full state before and after evaluation.

Combine the independently calculated contributions by addition.
For each total or derivative use the sum of the seven previous error
scales, each at least one. Require discrepancy below 2e−10 times this
sum. Compare unscaled physical derivatives by dividing the Java result
by the returned scale. Check the scale separately, starting from 0.1
and applying the [additional scaling](scale-gradient-audit.md)
at large positive components. Record a failure on an ambiguous scale
transition within 1e−8 of the threshold. Do not replace physical
gradients with minimizer directions. Check against both isolated
calculations and RDKit MMFF94 at default settings. Record the latter
separately at 2e−10 times the same scales. RDKit uses a relative
nonbonded threshold. Use 100 and verify all selected pairs are within
both default cutoffs. No minimization or random coordinate generation.
