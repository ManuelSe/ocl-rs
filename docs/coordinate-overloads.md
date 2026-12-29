# Graph construction and coordinate overloads

[GraphUtilityConstructionTest](../validation/java/src/test/java/GraphUtilityConstructionTest.java)
binds a concrete atomic-number comparator to a live molecule. The
order changes after an element substitution and carbon ties remain
stable. Four utility classes have compiler-supplied, stateless public
constructors. A methylammonium control distinguishes construction
from an explicit neutralization and standardization. The deprecated
AtomAssembler delegates to HydrogenAssembler. Five molecules exercise
the legacy path with hydrogen counts from bond valence.

[CoordinateOverloadTest](../validation/java/src/test/java/CoordinateOverloadTest.java)
uses all 125 points of an integer cube. Translation by (−2,5,1),
a positive quarter turn about z and scaling by one half yield
(−(y+5)/2, (x−2)/2, (z+1)/2). Coordinate, array and composed paths
must agree exactly. Water checks movement of both explicit H atoms.
Quaternion normalization is tested on scalar multiples of (1,−1,2,3).
Only norm and orthogonality are tested on unseeded random rotations.
No distribution or repeatability claim follows.

The two descriptor-aware constructors read a single butane pose,
with a helper built on the decoded order. A duplicate is suppressed.
In the absence of a helper, contains(Conformer) returns false even
for a stored instance, whereas the inherited contains(Object) finds
the very same object. The former is used as the novelty check by add.
The no-helper collection permits duplicates. A new proposal would
require clarifying the intended overload behavior.

A translated butane molecule has the same volume as the original and
both lack pharmacophore points. The default and explicit 0.5 weight
agree. Both return zero on the pin because an empty-list correction
gives 0/0. Applying [PR 192](https://github.com/Actelion/openchemlib/pull/192)
alone restores a score of one. The comparison release, parent and
combined build also give one. This check is linked to shape-001.
The test compares the two fit coordinate outputs. It does not assume
that a symmetric molecule has a unique atomwise alignment.
