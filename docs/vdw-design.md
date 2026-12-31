# MMFF pair calculation design

This development check isolates the pair term from atom typing and
neighbour enumeration. Take **all** 95 rows of the pinned
[van der Waals table](../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94/vanderwaals.csv).
Use both orders, including equal types. In a disposable process only,
assign each pair of type numbers to the two entries of a private
MMFFMolecule type cache. Restore the original entries on exit. The
underlying ions are just placeholders. No atom-type inference, chemical
plausibility or global force-field energy is tested in this part.

Use d = (2, −3, 6) times each of 1/8, 1/4, 3/8, 1/2, 3/4, 1 and 2 Å.
The norm is exactly seven times that scale. Translate the first
position to (1, −2, 4). Require finite energies, both radius and
well depth, donor and acceptor labels, and a six-component gradient
added to a nonzero vector. Keep the positions unchanged.

Independently read the decimal text, including the type gap at 83–86.
Use the [buffered 14–7 equations](https://github.com/rdkit/rdkit/blob/Release_2025_09_3/Code/ForceField/MMFF/Nonbonded.cpp)
and the [water calculation](mmff-panel.md). Compute with 64 decimal
digits. Use a central difference of scalar energies at r ± 10⁻¹⁶ Å
for the radial derivative. Compare again at half that step. Require
agreement within 10⁻²⁴ times max(1, magnitude) between the two
decimal estimates. Project onto the displacement and apply opposite
signs to the endpoints. Do not obtain derivatives from Java.

For binary64 require absolute errors below 2 × 10⁻¹⁴ for radius
in Å and depth in kcal/mol. For energies and each accumulated
gradient component require errors below 5 × 10⁻¹³ times the larger
of one and the expected magnitude in kcal/mol or kcal/(mol Å).
The factor allows for cancellation and rounding of powers, products
and the exponential. Inspect coincident atoms separately. Their
radial direction is undefined. Do not include them in the derivative
comparison. Use fresh processes with assertions enabled and disabled,
both endpoint orientations, and adversarial changes to recorded data.
