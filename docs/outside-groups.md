# Relative groups spanning components

A single marker was inverted on Cl–CHF–CHF–Br. The second component
is distinguishable from the symmetric chain Cl–(CHF)ₙ–Cl. Each of its
two sites belongs to a different group shared with the first chain.
The [group action](outside-design.md) requires two disjoint sets of
four alternatives. On the pin, decoding either ID permits all eight.

This is a synthetic example of lost configuration information.
The frequency of such structures in practice is unknown. The S3-A
assessment describes the consequence of a silent collision and the
evidence for it. It says nothing about prevalence.

## Decoded configurations and ID stability

For each of 22 partitions and each of two group types, the expected
count is two IDs. A join is an ID shared by different classes.
A split is a class given more than one ID. Both errors can occur
together even when the total count looks right.

| Build | Wrong sets | Joins | Splits | IDs changed on reading back |
| --- | ---: | ---: | ---: | ---: |
| Pin, parent and master separately | 5,632 | 88 | 88 | 0 |
| [PR 357](https://github.com/Actelion/openchemlib/pull/357) | 5,632 | 44 | 0 | 0 |
| Anchor change alone | 0 | 0 | 16 | 512 |
| PR 357 with anchor change | 0 | 0 | 0 | 0 |
| Previous integration | 5,632 | 44 | 0 | 0 |
| Revised integration | 0 | 0 | 0 | 0 |

The sentinel −1 marks a group which extends outside every meso
fragment. It was also used as a common fragment index when two such
groups were compared. Retaining both as independent anchors restores
the decoded alternatives. With this change alone, chains of length
five with mask 10 and seven with masks 20, 34 and 54 each give
128 unstable IDs. Including the changes from PR 329 alone alongside
the anchor correction leaves the same counts. The stereo ranking
changes in PR 357 suffice in this panel.

**Do not apply canonical-012 alone.** The draft requires PR 357.
If the earlier patch is squashed or modified, revalidate its contents
and the combination before lifting the block. Check persisted keys
before deployment. The current integration of 462 heads gives tree
`0994db136734b14f842dcb79b226529ece266116` without merge conflicts.

## Checks and limitations

[OutsideGroupsTest](../validation/java/src/test/java/OutsideGroupsTest.java)
also tests zero or one group spanning the components. Both controls
pass. The short Java example was run on nine builds including the
release. Independent probes with separated 3D coordinates corroborate
the example. This is engineering review. Scientific sign-off remains
open.

Within each assertion mode 197 neighbouring test outcomes were
unchanged for the pin and parent comparisons. The two combinations
were checked with 191 tests and six separate editor tests. The latter
need the corrected expectations in the combined build. All six passed
there. Comparing the original editor characterizations across assertion
modes initially gave different failures.

Eight adjacent stereo panels produced identical output before and
after the anchor change on both the PR and the integration. They
include 41,168 two-group chain cases. The [eight-leaf](relative-mirrors.md)
checks still fail twice in the integration. The uniform ring check
also fails with PR 357 alone, with or without the anchor change.
No general claim is made about arbitrary disconnected stereochemistry.

## Reproduction

Compile [OutsideGroups.java](../validation/differential/OutsideGroups.java)
with Java 21. Run it twice per build, with `-ea` and `-da`, supplying
only the compiled probe and that build on the class path. Save each
output as LABEL-ea.tsv or LABEL-da.tsv in a separate working directory.
Run `python3 scripts/outside_groups.py DIR/*-ea.tsv` from the project
root, replacing DIR with that directory. The reader checks the ordered
frame inventory and equality between assertion modes. Exit 2 retains
the [differences](../reports/outside-groups.json). Run
`python3 scripts/test_outside_groups.py` for the controls.

| Label | Source revision |
| --- | --- |
| source | 8b796f0e |
| current26 | 4a80692d9 |
| master | 46b34fc38 |
| oldgroup | 46a1935c6 |
| canonical-012 | c5aabd759 |
| pooled | 7d7ae1620 |
| union87 | be2f9c580 |
| union88 | 25dbe46ab |

Proposal and integration commits are local. Only the pin is required
for the reference suite. The separate observation file contains hashes
of raw frames for each recorded revision.
