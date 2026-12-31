# Bond and electrostatic checks on CCD trees

Use the [development selection](ccd-mmff.md) and the same two presentations
as [the van der Waals study](vdw-grid.md). Require every explicit bond
exactly once. Require RDKit 2025.09.3 MMFF94 types and bond constants
(absolute error below 2e−12 for force and length). Include parameters
even when coordinates are incomplete, omit all position-dependent checks
for those records.

Compare with a Python graph walk and RDKit partial charges. Include pairs
at least three bonds apart, with both absolute charges above 1e−5 and
distance strictly below cutoff in Å. Check the default and a distance
dependent dielectric with constant 2 at 4 Å. Require exact membership
and relation, absolute error below 2e−12 for charge products after division.
Use 332.0716 times this product, divided by (r + 0.05) raised to power
one or two respectively. Weight three-bond pairs by 0.75. Use the
[stretch polynomial](mmff-inputs.md) with the external parameters.

Accumulate energies (full and heavy pairs) and all Cartesian derivatives
per family independently. Compare each with error below 1e−10 times
the greater of one and the sum of absolute contributions. Reject nonfinite
results, near-cutoff ambiguities within 1e−13 and coincident sites.
Inspect parameter mismatches separately from functional differences.
