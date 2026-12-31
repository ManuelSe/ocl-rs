# Coordinated CO and explicit hydrogens

## Pinned observation

The BondOrderCalculator constructor accepts a 3D graph with supplied
single bonds or no bonds and allows explicit hydrogen. Its CO check
compares the number of ordinary heavy neighbours to a count that
includes both H and metal contacts. In H₂CO these counts are one and
three, even with no metal present. There is a warning about reassignment
of a final bond. With a C–O distance of 1.199 Å the resulting bond
order is three and the charges are −1 and +1. The two C–H bonds
are retained.

## Independent expectation

Each H requires one single bond. A neutral closed-shell C with two
such bonds has two remaining valence units. Both are needed by the
terminal O. A triple bond here gives a sum of five on carbon. This
failure is separate from ambiguous recovery of an unknown hydrogen
count. The coordinates are synthetic and are used to probe a cutoff.

## Checks and limits

MetalCarbonylTest checks appended and inferred C–H bonds, six
helper settings and the exact 1.2 Å boundary. Counting covalent H
at both ends restores the expected neutral double bond and preserves
the special case for Fe and Ni carbonyls. The covalent count must be
one even when a metal is present. Testing only for an additional
metal would still allow a coordinated H₂CO to pass. An O–H control
also prevents an oxygen bond order sum of four. The latter is an
exclusion test only. Its protonation and coordination state has
no reference assignment here.

The two guard changes were checked separately from the
[haloalkyne correction](tree-orders.md) and together in local
draft pdb-group-022. The Java 8 example, the regression and the
negative controls were run with assertions on and off. The pin,
release, proposal parent and upstream master gave the original
result. The isolated change, pooled patch and integrated proposals
gave the corrected result. The 135 adjacent outcomes were unchanged.
None of the 1,802 CCD trees changed with these two guards alone.
Prevalence in experimental coordinates remains unknown.
