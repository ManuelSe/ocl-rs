# Assignment costs and pharmacophore tree matching

After setup, run `python3 scripts/project.py test-java`.
[AssignmentPanelTest](../validation/java/src/test/java/AssignmentPanelTest.java)
checks the pinned Java implementation at 8b796f0e. All inputs are synthetic.
The [standalone solver](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/pharmacophoretree/HungarianAlgorithm.java)
uses no other OCL classes or resources and has no mutable global state.
The high-level call copies its matrix. Its step methods mutate work buffers.

## Exhaustive oracle

Enumerate injections from row indices to column indices without using row
reduction or zero covering. Compare both objective values exactly, allowing
any optimal tie break. Require each row once in row order, distinct valid
columns and unchanged input. The following cases use binary fractions
with exact sums.

| Matrix sizes | Alphabet | Matrices |
|---|---|---:|
| 1×1, 1×2, 1×3, 2×2, 2×3, 3×3 | 0, 0.5, 1 | 20,532 |
| 3×4 | 0, 0.5 | 4,096 |

A second panel uses Java Random seed 71333 on 25 shapes with one to five
rows and at most seven columns. Scores are integers 0 through 64 divided
by 64. Reverse both axes, double all entries and add the original row
index to every entry in that row. Every injection picks one entry per
row, so both extrema double and increase by r(r−1)/2 for r rows.
Transpose square inputs and check copy ownership. A 2×3 example has a
greedy zero in the wrong column and forces an alternating path.
Check its stars, primes, row and column covers and final matching.

## Caller checks

- [SymmetryCorrectedRMSDCalculator](../upstream/openchemlib/src/main/java/com/actelion/research/chem/conf/SymmetryCorrectedRMSDCalculator.java)
  minimizes squared distances within atom types. A tetrahedral CF₄ fixture
  permutes fluorines four ways. The distinct nearest F sites are each
  0.5 Å apart, and the carbon moves 1 Å. The fixed-pose result is
  √(2/5) Å. The squared distances and sum are exact.
- [TreeMatcher](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/pharmacophoretree/TreeMatcher.java)
  and [FragmentPTreeSearch](../upstream/openchemlib/src/main/java/com/actelion/research/chem/chemicalspaces/ptree/search/FragmentPTreeSearch.java)
  transpose tall matrices before maximizing and swap indices back. This
  follows the solver's example requiring columns ≥ rows. Test the adapter
  convention separately with a 3×2 matrix. Fragment search is inspected
  at source only.
- Match 36 ordered star pairs with three through five arms, rotating
  the second star's leaf labels. Each node has unit size and volume
  and a distinct one-hot feature. Verify every node appears once,
  and reconstruct the score from the reported partition. For [node similarity](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/pharmacophoretree/PharmacophoreNode.java)
  use 70% weighted Dice overlap with feature weights 3,3,3,3,1,1
  and 30% size overlap 2 min(x,y)/(x+y). A missing side or size ratio
  above two contributes zero. Average by combined node counts. Allow
  2×10⁻¹⁵ absolute error for rounding the weighted terms and short sum.
  Isomorphic stars must score exactly one. Search considers only a
  limited number of initial splits and extension cuts. On unequal stars
  the selected partition can depend on leaf ordering. With three and
  four arms, shifts 0 and 3 give approximately 0.936752 and 0.933333.
  The exhaustive optimum requirement applies to the assignment step only.

## assignment-001 · stalled minimum

The public entry point describes minimum and maximum assignment with
no sign restriction. Its internal maximum helper assumes positive
entries. For the cost matrix [−2,0] and [−1,0], the two assignment sums
are −2 and −1. Adding 2 to every entry preserves the minimizing pair
of columns and shifts the optimum to 2. The shifted control returns.

The unshifted case starts with maximum 0. Subtracting row minima gives
[0,2] and [0,1]. The first column is covered. The smallest uncovered
value is 1, but step 6 caps it at the original maximum 0. No entry or
cover changes, so steps 4 and 6 repeat indefinitely. The pinned test
runs a bounded sequence of the actual steps with shifts 0 and −1.
Separate JVMs calling the full solver returned the shifted control and
then hit a one-second external timeout on the unshifted input at
8b796f0e, 24c640de and 8172df5a. The unchanged state proves the loop
independently of timing. Both current chemical paths use nonnegative
matrices. No failure in their normal score ranges was established.

Initialize the minimum with positive infinity and retain the
old fallback when no smaller value is found. With the corrected expectation,
only signedMinimum failed before the change. All seven tests passed
after the isolated change on all three revisions. The patched solver
also passed 197,024 min/max comparisons using the exhaustive matrices
with shifts 0, −0.5, −1 and −1.5. All 49,256 unshifted assignments
retained the same column choices, including ties. Nonfinite inputs,
overflow, malformed arrays and direct tall calls remain outside this
panel.

In separate local challenges, reversing the objective and forcing all
matched columns to zero each broke five tests, including both chemical
callers. Raising the step 6 starting bound by one broke both reduction
witnesses. These checks are outside the routine mutation count.
