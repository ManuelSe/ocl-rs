# Polar features in a negative receptor image

[PolarImageTest](../validation/java/src/test/java/PolarImageTest.java)
uses the public calculation from [NegativeReceptorImage](../upstream/openchemlib/src/main/java/com/actelion/research/chem/docking/receptorpharmacophore/NegativeReceptorImage.java).
It checks a geometric model of complementarity on a synthetic surface.
The carbon lattice and isolated groups are probes. They carry no
prediction of binding affinity, solvent effects or protonation equilibria.

## Independent construction

Use a single carbon as the ligand centre. Surround it by the surface
of an 8 Å carbon cube sampled every 2 Å. Remove one face centre.
Place either a C≡N group pointing inward or an N–H donor at the opening.
The N is 2.8 Å from the ligand centre in both cases. The carbon is 4 Å
away in the first case and the explicit H is 1.8 Å away in the second.
The triple bond uses the named bond type and a separate order check.
Two distant carbon atoms keep the receptor bounds outside the ligand
grid, avoiding the known truncation in docking-016.

The nitrile lone pair points away from its carbon and requires a donor
in the image. The N–H axis requires an acceptor. In each case the
interaction target is exactly at the ligand centre. On a 0.25 Å grid
with 5 Å padding, the central cube spans indices 19 through 21 inclusive
in all axes. The test requires all 27 cells to be buried. Across this
cube N distances span 2.55 to less than 3.08 Å, inside the attractive
region of the [probe score](../validation/java/src/test/java/ProbeScoreAuditTest.java).
All shell carbon distances are at least 3.75 Å, beyond repulsion.

The cube diameter is √3/2 Å. Even the most distant two centroids in
it are closer than the minimum separation of 1.5 Å. The expected
single site is the arithmetic mean of the symmetric lattice, exactly
representable in binary at both tested origins. Check its ID, point
class, function and both centre accessors. The six signed axis choices
include cyclic coordinate permutations and translations. Removing the
wall must remove burial and both kinds of site. Removing the polar
group alone leaves burial without a polar site.

## Results

The pin, upstream 46b34fc3 and the combined tree 18becf9a passed with
assertions on and off. Each run covers twelve polar placements, three
controls and 405 burial checks. Assigning every emitted point the
acceptor label was caught by the nitrile assertion. The empty controls
still passed. This extends the [nonpolar tests](shape.md) without
claiming full validation of cavity shapes or the clustering algorithm.
