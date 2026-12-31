# Acyclic bond order reconstruction

Use the full 1,802-tree CCD development selection from ccd_vdw_input,
including any geometry previously excluded from force-field comparisons.
With neutral atoms and the stated conventional valences, deleting a leaf
fixes the order of its only remaining edge. Subtract that order from the
neighbour and repeat to determine every edge independently of the CCD
multiplicities. Verify all orders against the source before measurement.

Exercise the documented BondOrderCalculator input with only single
bonds supplied and with connectivity inferred from coordinates. Cross
both choices with retaining or omitting all H, reversing heavy atom
indices and applying a rigid coordinate change (y, z, x) with translation
by (2, -3, 4) angstroms. Preserve source indices through a separate map.
Compare connectivity, formal charges, exact order restoration, and
violations of conventional valence separately. Report exceptions,
reindexing differences, and rigid transformation differences even in
cases with imperfect recovery. Use a fresh calculator for each run.
Record unchanged pin, master and combined proposals, assertions on
and off. Heuristic disagreement with the deposited structure alone is
insufficient to label a defect. Ideal coordinates and removed hydrogens
may provide ambiguous evidence.
