# Reaction mapping and scoring

[ReactionMappingTest](../validation/java/src/test/java/ReactionMappingTest.java)
exercises the [mapping package](https://github.com/Actelion/openchemlib/tree/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/reaction/mapping).
Run `python3 scripts/project.py test-java`. The inputs are small graph
edits. No claim is made about chemical feasibility or a unique real
atom origin. Molecules have coordinates and CIP helpers before use.
For each pair of outputs require identical sets of positive labels,
no duplicates, and zero for unassigned atoms.

## Contracts and controls

The negative score penalizes a C–C single bond cut by 2, an ordinary
C–O cut by 1.9 and the alcohol-to-carbonyl order change by 1. For an
encoded oxidation rule the quarter penalty is 0.25. A substitution
with unassigned oxygen and nitrogen gives (1.9 + 1.9)/4. Implicit
hydrogen penalties are disabled in MappingScorer. Use dense numbers
for the array scorer. Reaction.validateMapping() compacts valid
sparse labels. Manual pairs and manual flags survive the graph
mapper even when numbers are normalized. Test merged components,
output offsets, excluded neighbors, null veto rows and cancellation.

## Pending review

- **mapper-001**. Forbid each same-element pair in turn in 36 small
  identity reactions. Of 335 assignments, 116 violated the veto.
  Checking expansion alone leaves forbidden starting pairs. Filter
  rank choices and select an allowed representative as well. The
  isolated fix and combined candidate respected all 335 constraints.
  This test does not address manual seeds contradicting a veto.
- **mapper-002**. Removing the terminal hydroxymethyl fragment of
  C(CO)C(O)CO with one C–C cut yields OCC(O)C. The output arrays
  preserve this match, scored −2. The Reaction overload writes a
  later sequence scored −5.8. Keep the selected arrays and graph
  count together. A separate sweep used all ordered pairs of 45
  small graphs including chains, aromatic rings and mixtures. Of
  42 pairs with multiple sequences, four scores disagreed with
  rescoring the mappings on each unchanged build. Verify the
  reported score again from the written atom labels. No disagreements
  remained on the isolated fix or the combined candidate.
- **mapper-003**. On ethane the two assigned carbon atoms come from
  a permutation. Only the earlier, obvious assignments currently
  contribute to the reported count. Keep the permutation count
  separate from the starting offset. Repeat the calculation to
  exclude duplicate counts.
- **mapper-004**. The center mapper groups atoms by element and
  isotope. Enforce the same requirement during graph expansion.
  Of 372 directed isotope cases, eight atom pairs crossed mass
  labels. The isolated change removed those mismatches. Isotope
  exchange and intentionally incomplete labeling need review.
- **mapper-005**. Encoding the same mapped rule without coordinates
  leaves ring information absent during scoring. Prepare reactant
  parities before reading them and scoring. Compare both encodings.
  Existing rules with coordinates and manual mapping are controls.
- **mapper-006**. One permitted application is spent before any
  rule can be applied. Count attempts at matched sites and leave
  the final unmodified search in place. Limits of zero, one and
  twenty distinguish this from changes to the scoring function.
  A positive finite limit may now cost more time.

The six corrections were exercised separately and together.
The veto and isotope patches touch the same predicate. In combination,
require both checks before accepting an adjacent pair. These proposals
do not modify the pinned source, rule set or reference results.
