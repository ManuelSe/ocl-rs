# MMFF94 nonbonded pairs on explicit CCD trees

Select exactly the 1,802 neutral acyclic development structures of
[the type and charge study](ccd-mmff.md). Keep the reference Cartesian
coordinates, including hydrogens, in Å. Test forward and reversed
storage of atoms within heavy and hydrogen blocks. Reverse the order
and endpoints of bonds in the second run. Preserve source indices.

For cutoffs of 4 and 100 Å require each unordered pair at graph
distance at least three and strictly below the distance cutoff
exactly once. Check all MMFF atom types and both scaled pair parameters
against RDKit 2025.09.3. Check the parameters again against the
[decimal table calculation](vdw-design.md). Use absolute limits of
2 × 10⁻¹⁴ in Å or kcal/mol for both checks.

Accumulate only the van der Waals contribution. Compare total and
hydrogen-suppressed energies and each component of the gradient at
the source geometry. Compute reference terms using the buffered
14–7 expression. Differentiate its dimensionless factors separately
and project the derivative along the pair direction. Require finite
observations and absolute differences below 10⁻¹¹ times the larger
of one and the sum of absolute contributions in kcal/mol or kcal/(mol Å).
This allowance includes binary64 accumulation and cancellation. Keep
ambiguous cutoff endpoints and coincident or nonfinite sites visible.
Repeat the entire capture in new JVMs. No structure optimization and
no claim of agreement with experimental binding energies.
