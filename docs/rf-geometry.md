# Interaction points, RF frames and contact selection

## Centers and planes

[InteractionPointPlaneTest](../validation/java/src/test/java/InteractionPointPlaneTest.java)
checks the two constructors of
[InteractionPoint](../upstream/openchemlib/src/main/java/com/actelion/research/chem/interactions/InteractionPoint.java).
A single atom exposes its live coordinate. A group retains its index
array and computes a fresh arithmetic mean whenever its center is
requested. Moving an atom changes subsequent means. Editing a previously
returned group center leaves the molecule unchanged.

The least-squares plane test places six carbons on a regular hexagon of
radius 1.4 Å. Its plane axes are (1, 2, 2) and (2, 1, −2) divided by
three. Either sign of (2, −2, 1) / 3 gives a valid unit normal.
An alternating displacement of ±0.04 Å along this normal has zero
mean and zero covariance with either in-plane direction. Its sum of
squared residuals must be 6 × 0.04² Å². Both index orders and two
translations are checked to 2 × 10⁻¹² for rounding in the decomposition.
A unique normal is not assumed for a line or single point.

## Local frames

[RfFrameTest](../validation/java/src/test/java/RfFrameTest.java) covers
all 13 [InteractionGeometry](../upstream/openchemlib/src/main/java/org/openmolecules/chem/interaction/rf/InteractionGeometry.java)
classes, including the unsupported and isolated-site conventions. Atoms
are indexed by SMILES order. Coordinates specify analytic frames in Å
and do not describe optimized structures.

For the defined frames the interaction site is at the origin. The
reference direction points along positive x. A remote site (x, y, z)
with each component ±1 has angle arccos(x/√3). A three-connected planar
site uses the opposite plane normal when x changes sign, giving
arccos(|x|/√3). With the far reference projected along positive y, the
unsigned torsion is π/4 for positive y and 3π/4 for negative y. Changing
the sign of z reverses the signed turn while preserving its magnitude.

There are 416 placements across the original frame, two proper rotations
with translations and one reflected frame. Each placement checks both
constructors, updating an existing frame and resetting it with a null
point. A 5 × 10⁻¹¹ radian tolerance accommodates the truncated one-third
factor in the three-neighbor centroid. Classes 2 and 7 deliberately set
an arbitrary laboratory reference at offset (1, 1, 1). Their angles are
rotation invariant, but a quarter turn changes the example torsions
from zero to π/2. This is recorded as a convention.

## Equal distances

[RfContactTieTest](../validation/java/src/test/java/RfContactTieTest.java)
uses waters identified as `O_water` and `Water`. The oxygen radius of
1.5 Å makes the relative separation d − 3 Å. The 0.5 Å cutoff excludes
exactly 3.5 Å. The immediately adjacent binary64 values distinguish the
two sides. A deliberately overlapping collinear site tests occlusion
separately from the chemically separated contacts.

**docking-004** affects
[RFInteractionList](../upstream/openchemlib/src/main/java/org/openmolecules/chem/interaction/rf/RFInteractionList.java).
At ±3.2 Å, opposite waters are unobstructed. Requesting all contacts
returns one. Moving either water out by 0.001 Å restores the pair.
The candidate adds the protein atom index as the secondary ordering
key for the set of partners of one ligand atom. With three equally
distant visible sites all three are retained. Shortest-only mode still
selects the lowest index among visible ties. Any newly retained site
also takes part in the existing visibility check.

## Verification

Run `python3 scripts/project.py test-java` after integration. Focused
`javac -proc:none` and `java -ea -jar <junit-console> execute` runs
passed seven tests twice on pin `8b796f0e`, on release 2026.12.2 and
snapshot `4a80692d`. Corrected expectations failed only the tie test
on each unchanged parent. The isolated Java 8 fix passed all seven.
The exact example printed 1 on each parent and 2 on its overlay.
Scratch mutations selecting the largest singular direction, the closer
plane normal or an inclusive cutoff each failed the intended test.

An additional sweep with Java random seed 84 used two through six sites
on distinct shuffled Cartesian half-axes. For each size, 24 sets were
tested at tied and untied distances between 2.85 and 3.35 Å, in both
list modes. Across 480 lists per build only the 120 tied all-contact
counts changed, from one to the number of sites. Scoring against RF
density maps and independent scientific review remain separate work.
