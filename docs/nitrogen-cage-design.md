# Bicyclic nitrogen protocol

Use two junctions connected by three internally disjoint paths.
Vary the three edge counts from one through nine in sorted order,
excluding parallel edges. At the first junction use neutral N and
at the second use CH, neutral N, a positively charged N with a methyl
substituent or a carbon with an exocyclic methylene. All internal
vertices are methylene units. Include strained graphs to test the
heuristic. No stability or inversion barrier is inferred.

Compute rings as pairwise sums of path lengths. Check every graph
with all six path orders, both vertex numberings and both orders
of bond insertion. Require the same bridge decision, smallest ring
and canonical identity. Repeat with ring and stereo helpers.
Use controls with two monocyclic branches and the adamantane cage.
Check the explicit flat nitrogen query separately. Retain differing
heuristic calls for investigation before asserting specific results.

## CCD extension

Use the 41,857 development graphs from the existing mmCIF reference.
Restrict to complete ideal coordinates and ordinary neutral closed-shell
CHNOFClBrI graphs with explicit hydrogens and integer bonds. Keep every
three-coordinate N for which all three neighbours remain connected after
N removal. Derive the smallest cycle through N by three shortest paths
after deletion. This definition includes fused aromatic examples.
Measure distance in angstroms to the plane of the three neighbours for
descriptive stratification. An ideal geometry cannot measure inversion
rates. Never infer persistence of a nitrogen configuration from it.

Compare both atom orders and x reflections on the original heavy graph.
Require shortest cycle agreement and the same bridge decision. Compare
the assigned absolute tetrahedral parity under reflection when available,
and report ambiguous cases separately. Repeat in the combined build.
