# Torsion selection, likelihood and keys

[TorsionChoiceTest](../validation/java/src/test/java/TorsionChoiceTest.java)
uses linear alkanes and a fresh rigid fragment cache. Run
`python3 scripts/project.py test-java`. For butane through hexane,
each of n−3 internal bonds has three choices and each rigid fragment
has one. The systematic strategy must visit 3, 9 and 27 distinct
combinations respectively, then stop. Each probability is positive
and their sum must be one within 10⁻¹². Check the one-result budget
through the public wrapper separately.

Random generator state is compared to java.util.Random after a known
advance. Sixteen seeds reproduce the same subsequent choice. The
adaptive strategy with a preferred first draw is checked against
the maximum contribution over the complete 27-state product. An
initial test assumed the preferred state had zero indices. Inspection
showed that index order does not establish probability order. This
comparison checks selection, leaving the weights to separate tests.

Setting the contribution before either attachment or strain follows
the generator's call order. For four weights, both attachment orders
and strains 1.36 and 2.72, likelihood must decrease by factors of
ten and one hundred respectively (absolute tolerance 10⁻¹⁵).
Reassigning the contribution after attachment remains outside scope.

## Key contract

The pin, 2026.12.2 and 4a80692d inherit identity hashing even for
equal copies. A HashSet lookup missed the copy in the standalone
example. The test checks the declaring class to avoid depending on
identity hash collisions. Null and an unrelated type throw. Zero
keys for pentane and a 37-carbon chain compare equal in the short
direction and throw in the long direction.

The proposed conformergen-006 uses all encoded words for equality and
hashing. Ordering compares the common prefix then length. The 729
ordered hexane pairs retain their signed order. The corrected tests
passed on the isolated and combined builds. A pin overlay passed 20
tests including generator state, stopping and ensemble controls.
The normal generator uses a sorted set with one encoder. No changed
conformer output is claimed. Distinct encoders can still produce the
same words. Keep the S1-A rating separate from collision scoring.
