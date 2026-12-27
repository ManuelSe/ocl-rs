# Cartesian derivatives of donor and exit directions

## phesamath-004

[BondDirectionGradientTest](../validation/java/src/test/java/BondDirectionGradientTest.java)
compares the public derivatives in [DonorPoint](../upstream/openchemlib/src/main/java/com/actelion/research/chem/phesa/pharmacophore/pp/DonorPoint.java)
and [ExitVectorPoint](../upstream/openchemlib/src/main/java/com/actelion/research/chem/phesa/pharmacophore/pp/ExitVectorPoint.java)
with geometry and displaced scores. Both classes normalize the directed
bond in `updateCoordinates`. The donor points from the heavy atom to its
hydrogen. An exit vector points from the core to its exit atom. The center
is the hydrogen for a donor and the core for an exit vector.

### What is differentiated

The [point comparison](pharmacophore-vectors.md) uses the dot product
clipped at zero. The `getDirectionalityDerivativeCartesian` declaration
does not spell out a clipping or accumulation contract. Following the
[acceptor equation](acceptor-gradient.md), hold the supplied reference d
and factor s fixed. Evaluate the directional term s(d·u)/3. At positive
dot products this has the same derivative as the weighted
[PPGaussian similarity](../upstream/openchemlib/src/main/java/com/actelion/research/chem/phesa/pharmacophore/pp/PPGaussian.java)
s(2 + d·u)/3. All numerical score checks stay on that branch.
This isolates direction from any movement of a Gaussian center.
No derivative of the clipped score is claimed at or below zero.

Write r = end − start in Å, L = |r| and u = r/L. An infinitesimal
radial displacement leaves u unchanged. A perpendicular displacement
turns the bond through its transverse displacement divided by L.
Thus the end gradient is s[d − (d·u)u]/(3L) per Å. The start gradient
is its negative. For s = 0.75, d = (0.6,0.8,0) and a unit bond along
x the score is 0.65. Its end gradient is (0,0.2,0). On the pin both
methods give (0.15,0.2,0), the derivative for the unnormalized bond.
Doubling L should reduce the transverse component to 0.1.

### Scope of the proposed change

A shared package-private helper differentiates the normalized vector
using the Cartesian argument in atom-major xyz order. Both methods
still assign the six endpoint entries, preserving all unrelated slots.
The historical callers passed complete Cartesian arrays. Direct callers
that supplied null or truncated coordinates because the argument was
previously ignored must now provide both positions. When squared length
rounds to zero, direction is undefined and the proposed helper leaves
the destination untouched. This is a boundary policy, with no assertion
that a unique derivative exists. No finite cutoff or substitute direction
is introduced. Extreme scales are outside this comparison.

Commit 148e9614 removed the two callers in `EvaluableFlexibleOverlap`.
No active invocation was found in pinned or comparison sources. Exit
point creation is commented out in `PharmacophoreCalculator`, but direct
construction and decoding are available. The change concerns direct
users of the public derivative methods. No change to current optimization,
docking scores, forward vectors or comparison values is claimed.
The carbonyl calculation in phesamath-003 and the exit connection label
in ppoint-001 have separate tests and source hunks.

## Evidence

- `unitDirection` uses the exact unit case above. `cartesianScores`
  generates 96 frames with Java seed 222. Sample a unit axis u with
  z between −0.9 and 0.9 and azimuth θ. Its unit tangent is
  t = (−sin θ, cos θ, 0). Set d = 0.6u + 0.8t, giving an independent
  expected end gradient 0.8s t/(3L). Vary length from 0.6 to 2.5 Å,
  translate the origin, and alternate s = 0.75 and 1. For both point
  types, nine coordinates and ±1e−5 and ±5e−6 Å displacements give
  3,456 centered comparisons. The analytic bounds of 1e−14 to 2e−14
  cover double rounding. The unit and spatial difference bounds of
  1e−10 and 2e−9 per Å cover truncation and subtraction error divided
  by the step.
- `remappedCoordinates` uses a nonidentity index map, a prefilled
  destination and a new Cartesian direction with the old direction
  cached. `undefinedAndAligned` separates coincident sites, a parallel
  reference and zero weight. `nondirectionalControls` checks aliphatic,
  ring, charge and simple point derivatives against a constant vector
  score. It also exercises point copies, center IDs, coordinate refresh
  and remapping, including the charge neighbor list.
- An additional local replay used parser seed 2, explicit hydrogens
  via `ConformerGenerator.addHydrogenAtoms`, CIP helpers and
  `PharmacophoreCalculator.getPharmacophorePoints` on `CO`, `CN`,
  `CC(=O)N`, `CCO`, `C1CCNCC1`, `c1cc[nH]c1` and `NCCO`.
  For `CC*` set atom 2's custom label to 12 before expansion and decode
  `e 1 2` with `ExitVectorPoint.fromString`. For each of the resulting
  11 donors and one exit vector put the endpoint at the start plus
  L(2,−3,6)/7 for L = 0.95, 1.02 and 1.49 Å. With d = (0,−0.6,0.8)
  and s = 0.75 compare all coordinates at the two steps above.
  The largest absolute error over 1,980 comparisons per build decreased
  from 0.20214823 to below 1.2e−11 per Å. The score stayed at
  0.75(2 + 6.6/7)/3.

## Verification

Direct JUnit with assertions enabled passed all five methods with
their respective original and proposed expectations on 8b796f0e,
2026.12.2, 4a80692d and local cumulative 3eb442f4. Corrected assertions
on unchanged builds failed all except `nondirectionalControls`.
The Java 8 draft example gave 0.15 and 0.20 before, then 0.00 and 0.20
after, on all four builds. The 124-test pin replay passed on the parent,
with the isolated change, with phesamath-001 through 003 including the
transformation prerequisite, and with all four changes. The cumulative
replay with the earlier point controls passed 37/37 before and after.

Offline Maven with `-Dtest=BondDirectionGradientTest,AcceptorGradientTest`
passed nine tests on the pin. Separate mutations corrected the donor
only, omitted inverse length, reversed the start sign or accumulated
instead of assigning. Each caused at least two failures. The proposed
change awaits review.
