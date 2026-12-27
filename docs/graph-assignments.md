# Complete graph assignment identity

AssignmentTest treats a match as a partial one-to-one map from query point
to base point. The reference key uses one integer per query point and −1 for
unmatched points. Neither insertion order nor an attached score changes that
key. The score still determines compareTo. This distinction matters because
CompleteGraphMatcher uses a hash set to reject duplicate extensions.

## flexmatch-010

Four points on each side allow 1 + 16 + 72 + 96 + 24 = 209 assignments.
All 43,681 ordered pairs were compared. On the unchanged builds, 288 pairs
of distinct assignments compare equal, each with different hash codes.
A list containing 0→0 reports that it also contains 0→1, while a hash set
correctly retains them as separate keys. Comparing against null or another
type throws. This discrepancy is separate from singleton scoring.

The count follows independently by fixing the k query indices, assigning
k − 1 distinct base points, then choosing two different remaining base points
for the final query index. The contributions at k = 1, 2, 3, 4 are 48, 144,
96 and 0. The implementation skips the highest occupied index, while hashing
already includes it. The proposed change checks that index too and returns
false for incompatible objects. Scores, hashing, display size and the mutable
backing storage are unchanged. As with other mutable keys, a solution must
remain unmodified while it belongs to a set.

## Controls and verification

Reverse insertion, different scores, sparse assignments through index 126,
copying, subclass comparison and reset are exercised. The pinned test records
the discrepancies. The separate candidate requires zero false equalities and
the same 209 keys. It leaves ordering by score unchanged.

A supplemental six-point enumeration compared all 13,327 hashes byte for
byte across runs. Every assignment inserted once, was found again with pairs
in reverse order, and rejected that duplicate. Complete graphs of two through
five equivalent oxygen interaction points with equal edge histograms retained
2, 6, 24 and 120 optimal assignments respectively. Their order and cumulative
extension counts were compared too. No change in these matcher results was
observed. Incorrect equality can affect direct comparisons even when a hash
set uses different hashes and never compares the affected keys.

The three AssignmentTest cases entered 18/18 SolutionCompleteGraph methods,
75/76 lines and 23/24 branches on the pin (JaCoCo 0.8.13). The remaining
branch formats an empty solution. Run the JUnit console with -c AssignmentTest
and -c FlexMatchTest to exercise both panels. On 8b796f0e9e24, fca222ead6ce
and 4a80692d978b, all 27 passed with the applicable observations or corrected
expectations. Each Java example and test pair was run before and after the
isolated change, both with and without the prior matching candidates. Only
assignmentIdentity changed outcome when the assignment fix was toggled
against a fixed set of expectations.

Worktree integration with `python3 scripts/project.py verify` passed 918
tests with 119 previously registered differences before registration of the
new candidates. Rust implementation remains blocked.
