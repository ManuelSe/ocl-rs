# Checking related changes before publication

A local approval is tied to the reviewed commit and text. The service
rechecks the current upstream and the other open heads before pushing.
The [merge simulation](../scripts/review_merges.py) is also usable
offline. It has no publication or approval operation.

## Related changes

Start with the requested change. Include each proposal touching any of
its files, then follow the additional files from those proposals until
no more proposals are reached. A change to two files can connect two
otherwise independent sets of edits. The review app supplies draft
revisions and still-open submitted heads from its catalog. The full
open list is checked regardless of author. For an unknown or changed
head, inspect both current and previous filenames. An overlap with
the selected group or unavailable paths stops submission for review.

Compare the selected file lists with the actual Git changes. Rehearse
overlapping pairs in both orders directly and from the current upstream.
Merge the related changes in sorted and reversed order, with ordinary
merge parents and again with squashed commits. Require the same tree
for all four histories. Check for redundant changes and empty upstream
diffs. Scratch objects are written outside the checkout. The simulation
does not establish semantic independence or cover every permutation.
A new upstream update between the check and publication is still possible.

## Verification

Run `python3 scripts/test_review_merges.py`. The ten local history tests
include an indirect conflict that passes a direct neighbour check.
Missing paths, a false path claim, a changed PR and a rename source
are also covered. Recheck the full set separately when regrouping.

At upstream 46b34fc3, all 451 heads in the December 29 review were
partitioned into 247 groups. The largest contained 40 heads. The
groups reproduced all 479 overlapping pairs. No group was blocked
by Git. The independent full-set tree was
`78811c5e26088025697484b810a7bac2e4526fff`. The local service
also reproduced the old molfile conflict in a dry run. The explicit
molfile-003 approval hold and the separate dependency checks still
apply regardless of a successful simulation.
