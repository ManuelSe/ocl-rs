# Torsion relevance with disconnected components

## rotation-006

[TorsionRelevanceTest](../validation/java/src/test/java/TorsionRelevanceTest.java)
uses hexane, Na⁺ and Cl⁻ with fixed atom maps. Reverse the stored endpoints
of the second carbon bond without changing the geometry or the graph.
[TorsionRelevanceHelper](../upstream/openchemlib/src/main/java/com/actelion/research/chem/conf/TorsionRelevanceHelper.java)
gives 1.0 for the forward direction and 0.5 for the reverse. Both overloads
use the size of the group on one side and subtract it from the total
atom count to obtain the other. Both ions thereby end up on one side,
even though neither is attached.

The invariant is endpoint symmetry. The proposed numerical convention
retains the existing global denominator N from `getAtoms()`. A cut at
the second bond leaves two and four attached sites. Twice the smaller
count divided by eight gives 0.5 either way. The three internal weights
must therefore be 0.5, 0.75 and 0.5. A terminal bond keeps 1/N and a
ring bond keeps 0.33. Adding spectators can still affect N. Calculating
N separately for every component would change existing results even
for balanced cuts.

The candidate uses `getSubstituentSize` in each direction, as already
done by `TorsionDB` for its own choice between two ends of an sp chain.
Each internal acyclic bond costs one extra traversal and two temporary
arrays of length N. The tested scope is ordinary covalent graphs.
Zero-order metal coordination and isotope-specific classification are
outside this comparison.

## Executable checks

- `spectatorPermutations` covers six component orders, 32 ways to orient
  five C–C bonds and implicit or explicit ordinary hydrogens, giving 384
  cases. All five bond weights, a mask, an index list with a repeated
  entry, descriptor weights and site identities are checked exactly.
- `descriptorBoundary` moves the first carbon through ±7.49°, ±7.51°,
  ±10°, ±14.99° and ±15.01° around an x-directed axis. Only one torsion
  changes. For magnitude d in degrees and first weight w, dissimilarity
  is d × w / (180 × sum of weights). The absolute tolerance 2e−7 allows
  for float angle storage and wraparound. Equivalence requires d × w
  at most 7.5°. The unweighted control uses unit weights and 15°.
  Both comparison directions and `ConformerSet.add` are checked for 480
  pairs across six component orders and four bond orientations.
- `proposalAngles` replays 384 seeded [Metropolis proposals](structure-rotation.md)
  and reversals. For maximum weight R and chosen weight w the magnitude
  in degrees is 60 − 55 × w/R. Masked ends supply zero for the minimum.
  Cross products of the bond axis with the two neighboring directions
  give independent signed dihedral changes in carbon order. All ions
  must remain fixed. Angular and coordinate bounds after repeated
  rotations are 2e−12 radians and 2e−12 Å respectively.
- `connectedControls` follows the one-fragment restriction in
  `MolecularFlexibilityCalculator.calculateMolecularFlexibility`. It
  checks all 32 connected hexane layouts against the COD peak and gap
  calculation in `FragmentGeometryTest.molecularFlexibility`. The active
  weight fraction is (4 + 6 + 4) / (1 + 4 + 6 + 4 + 1). The 2e−7 absolute
  tolerance covers float arithmetic. `ringAndBalancedCut` checks butane
  and cyclohexane in both component orders.

## Consequences and limits

The two relevance overloads, weighted descriptor APIs and Metropolis
helper document no one-fragment restriction. For a 10° difference,
`ConformerSet` retains two conformers in forward order and one in
reverse. Dissimilarity changes from 0.02469136 to 0.01587301. After
correction both directions retain one at 0.01587301. With seed 1234
the first proposal magnitude changes from 32.5° to 23⅓° in the
forward case. Changing one weight can affect moves at other bonds
because the maximum is shared.

`ConformationSelfOrganizer` uses weighted torsion descriptors.
`ConformerSetGenerator` aims to generate the canonical largest fragment,
with descriptor setup covered separately in the conformer index tests.
The Metropolis constructor in `FlexibleShapeAlignment` is commented
out. The demonstrated effects concern direct public calls. No claim
is made about final generator yields or alignment scores.

## Verification

The five methods passed offline Maven with `-Dtest=TorsionRelevanceTest`.
Direct JUnit runs with assertions enabled passed on 8b796f0e, 2026.12.2,
4a80692d and the local cumulative 66e4b665 using original observations
before and corrected expectations after the isolated change. On each
unchanged build the corrected expectations failed the first three
methods listed above. The Java 8 draft example printed 1.0 and 0.5 before
and 0.5 twice after. Changing only the indexed overload failed two
methods. Component-only normalization failed four. All 64 nearby
rotation, generator, conformer and self-organization tests passed on
the pin before and after.

A separate local check used raw carbon edge lists. For each extra chain
length 0, 1, 2 or 5 and each main size 5 through 12, build a path, a
path with its final carbon attached to carbon 1 instead, and both forms
with a 0–3 ring closure. For each graph take 100 trials with one Java
Random stream seeded at 211. Shuffle atom indices, shuffle edge indices
and draw one boolean per edge to exchange endpoints. For each removed
edge expand reachable sets from both ends by repeated passes over the
remaining edges. Equal sets indicate a ring. Otherwise the smaller set
defines the attached count. Compare the full and reversed-index calls.
Both pin and cumulative runs gave the same totals.

| Extra sites | Weights checked | Original mismatches | Candidate mismatches |
| ---: | ---: | ---: | ---: |
| 0 | 25,600 | 0 | 0 |
| 1 | 25,600 | 5,697 | 0 |
| 2 | 28,800 | 5,829 | 0 |
| 5 | 38,400 | 9,050 | 0 |

Every discrepancy was an overestimate for an internal acyclic bond.
The proposed change awaits review.
