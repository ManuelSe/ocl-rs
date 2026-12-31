# Group labels and recovered parities

The pin, upstream master and [PR 357](https://github.com/Actelion/openchemlib/pull/357)
all split equivalent AND drawings. No change of atom order or helper
level is required. Both examples were checked with no explicit preparation,
neighbours, rings, parities, CIP and both symmetry modes. The reference
tests retain the observations. The candidate assertions are separate.

## What should stay fixed?

[NumberOrderTest](../validation/java/src/test/java/NumberOrderTest.java)
changes just two group numbers. In Cl–(CHF)₈–Cl, sites 1, 2 and 4 form
one group, 3, 6 and 8 another. Sites 5 and 7 are absolute. The same
failure can be seen on a six-membered ring. The inputs were prepared
independently using SMILES and explicit wedge drawings. A change of group
name cannot affect membership or identity. The documentation above
Canonizer.canRecursivelyFindCanonizedParities also specifies independence
from absolute group numbers.

The maximum in canGetESRGroupRank is selected from the sorted member
ranks, highest first. If the current best group wins the highest
comparison, the loop continues and a smaller rank can reverse that
decision. The two-line correction stops the comparison in both
directions. Equal lists retain the same treatment.

[RecoverGroupTest](../validation/java/src/test/java/RecoverGroupTest.java)
uses one chlorine and three fluorines on cyclobutane. The centre opposite
chlorine is alone in one group. The others belong to a second group.
Reversing the single marker exchanges the two possible assignments of
that group. With the four markers initially down, the two independent
flips give bit patterns 0, 4, 11 and 15. Ring reflection reduces them
to representatives 0 and 4. Changing the marker at chlorine alone
instead gives a separate set. The tests distinguish the two sets
and distinguish AND from OR.

In the trace two ring paths remain tied. A relative marker whose
orientation is unresolved may determine the order of the arms at a
different centre. The last normalization attempt then precedes recovery
of both missing parities. In the proposed change an absolute or
provisionally oriented centre is tried first. Group normalization is
completed when recovered centres belong to different groups or a
provisional orientation was needed. A general late pass changed 112
passing chain keys. A simple count of recovered centres changed 832
passing ring keys. Both variants were rejected.

## Independent checks

[CrossLabels](../validation/differential/CrossLabels.java) generates
all 256 marker words per type. Flipping either group XORs the word
with 11 or 164. Reversing the chain reverses the eight bits and
complements them because the two backbone neighbours trade places.
The four alternatives modulo reversal give 64 distinct sets per type.
Each ID is compared across group exchange, chain reversal and a read
back through IDCodeParser. The pin splits every AND case. On the pin
the OR label check alone appears to pass. All 256 OR readbacks fail
and all 256 OR label checks fail on PR 357. Both group types on the
pooled revision give 64 keys, without joins, splits or readback drift.

[DoubleRing](../validation/differential/DoubleRing.java) anchors
position zero at chlorine. Every other substituent is fluorine.
Two disjoint, nonempty groups are assigned in numeric mask order.
Unassigned sites are absolute. All masks are used for three through
six sites. At seven and eight sites only individually reflection-
symmetric masks are used. All words and both types are included.

Five comparisons cover inversion of each group separately, joint
atom shuffle and label exchange, reflection, and label exchange alone.
The reflection sends site i to −i modulo the ring size and complements
the word. A separate reader checks the expanded configurations and
records shared keys. Distinct partitions with the same expansion
are counted as other representations. That diagnostic is excluded
from the five checks because identical expansions do not prove
identical group descriptions.

## Ring results

An axis case has at least one allowed word in which every off-axis
pair of reflected sites carries opposite marker bits. This can make
the two arms indistinguishable at a fixed site. Retain this entire
subset. The simple expansion reader cannot settle the interpretation
of pseudoasymmetric sites. In particular, its 4,848 disagreements
and 3,056 shared-key flags on the final tree are not separate
confirmed defects.

| Build | Failed rows of 61,000 outside the axis subset | Failed rows of 36,664 in the axis subset |
| --- | ---: | ---: |
| Pin and master | 42,208 | 10,160 |
| PR 357 | 22,592 | 5,104 |
| Earlier pool | 16,704 | 5,104 |
| Revised pool | 1,824 | 4,848 |
| Revised pool plus PR 329 | 0 | 4,848 |
| Prior integration | 11,104 | 5,104 |
| Revised integration | 0 | 4,848 |

[PR 329](https://github.com/Actelion/openchemlib/pull/329) accounts
for the remaining 1,824 differences outside the axis subset. Adding it
to the revised pool reproduced both integrated files byte for byte.
That separate addition changes 3,024 previously passing keys. Adding the two new changes to the earlier pool repairs
15,136 rows with zero changed passing keys. Neither individual
change on PR 357 changed a passing ring key or added a failed check.
The revised integration repairs 11,360 rows and changes 7,640 keys.
None of the 81,456 keys passing the five checks changed. The earlier
[chain comparisons](pending-groups.md) now have no inversion errors
in 41,168 two-group cases. All 20,736 one-group cases remain unchanged.

The two changes are pooled with canonical-012 and canonical-013. The
draft is based on the exact PR 357 head. Separately, the 462-head
merge simulation passed in four aggregate orders and four checks
for each of 521 overlapping pairs. All 191 adjacent test outcomes
were compared with the corresponding baseline, including existing
failures. The EightLeafGroups failure is still present. UniformGroups
still fails on the pooled revision and passes on the integration.
Neither failure is new. No independent acceptance is implied.

## Replay

Compile CrossLabels.java, DoubleRing.java and PendingRing.java in
validation/differential together against the reference jar. Run each
of the first two classes with the indicated jar on the class path.
Save standard output as BUILD-CLASS.txt. Use the following build
labels. Candidate revisions are local.

| Label | Revision |
| --- | --- |
| pin | 8b796f0e9 |
| master | 46b34fc38 |
| pr357 | 46a1935c6 |
| pool12 | 96cd50a9b |
| canonical-014 | 847a9c4e3 |
| canonical-015 | a5c36cfdb |
| pool | 56d395777 |
| plus | 250a77937 |
| union91 | 4ae269e9b |
| union93 | d084f66bf |

Run `python3 scripts/group_order.py DIR` to compare the captures with
the [report](../reports/group-order.json). Exit 2 retains the observed
failures. The reader checks the complete input sequence and recomputes
both inversion flags and both representation relations. Run
`python3 scripts/test_group_order.py` for six small controls.
