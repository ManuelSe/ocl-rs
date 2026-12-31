# Four mapped ligands in public reaction records

Apply the [grant protocol](grant-stereo.md) to a separate class of sites.
Keep a neutral, explicitly marked carbon with four single bonds, no H and
four different nonzero maps, preserved on both sides. Require constitutional
distinction on each side by iterating element and sorted neighbour colours.
Stop at stable partition or four rounds. Ignore maps, bond order, charge,
H count and stereo in this refinement. A tie excludes a site. Distinction
is sufficient since every graph automorphism preserves these colours.

Predict clockwise for @@ in written order. Include the predecessor first
if present and place ring neighbours at each local digit. For an initial
atom no virtual H has to move. Transform to ascending map order by the
sign of the permutation. Keep both roles separate. Require exact agreement
of site, label, ligand maps, hydrogen count and configuration with an
independent RDKit parse and all eight [native stages](transit-design.md).
Check both assertion modes. Count all discrepancies before investigating
them. Reserve a fifth of product compositions as before. Site overlap
with previous methine studies is impossible, row overlap is allowed.
