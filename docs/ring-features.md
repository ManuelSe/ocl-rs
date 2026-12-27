# RingCollection and RingHelper

[RingFeatureTest](../validation/java/src/test/java/RingFeatureTest.java)
uses hand-built cycles, a chorded decagon and alternating bond patterns.
[RingPanelTest](../validation/java/src/test/java/RingPanelTest.java)
already compares cycle sets under graph edits. The additional tests call
the public constructors, position and membership operations, shared-ring
lookup, feature flags and aromaticity routines directly.

## ring-001

The [constructor](../upstream/openchemlib/src/main/java/com/actelion/research/chem/RingCollection.java#L95-L109)
already requests neighbour helpers, but only after reading the heavy
atom and bond counts to allocate feature arrays. Both counts require
valid neighbours. The constructor has no documented helper precondition.
With fresh cyclopropane, feature assignment attempts index zero in an
empty array. Calling the same constructor again can hide the defect
because the first attempt already prepared the molecule.

The test uses a fresh input per attempt. For sizes 3 through 7 in four
modes it compares direct construction with the indirect path through
`RingHelper`. It also builds an open chain, prepares CIP helpers, then
closes the chain. The stale bond count is enough to trigger a failure.
A caller that prepares neighbours after the last edit avoids this
defect. The proposed patch moves the existing request before allocation.
It neither requests ring helpers recursively nor changes hydrogen policy.

The control runs both constructors with neighbours, rings and CIP
prepared, covering sizes 3 through 12. Simple cycles have one ring when
the size threshold includes them. Above the default threshold, large-ring
mode supplies sizes without adding a small ring to the collection.

## ring-002

The decagon has one chord between vertices 0 and 4. Its two perimeter
paths have four and six edges. Including the chord gives cycles of five
and seven. The chord therefore has smallest ring size five, independent
of aromaticity. Alternating perimeter double bonds give the azulene
case. Both rings are aromatic but the chord has no aromatic flag.

All inputs have CIP helpers prepared. In small-ring aromaticity mode
the pin reports zero for the chord. The [flag cleanup](../upstream/openchemlib/src/main/java/com/actelion/research/chem/RingCollection.java#L624-L625)
clears the entire packed value, including the low size bits. When large
rings are requested too, the later size pass restores five. The proposed
mask keeps the size and clears the flags. Forty variants cover both
alternating patterns, ten rotations and reflection. Controls check the
other modes, member indices, wraparound, actual bond endpoints and
nonshared perimeter edges. When both arguments to `getSharedRing` denote
the chord, either ring contains it. The test fixes the answer only for
a distinguishing pair.

## Aromaticity controls and limits

A five-membered diene is tested with carbon, nitrogen, oxygen or sulfur at
each remaining position. The lone-pair donor supplies two electrons in
the heterocycles. A neutral saturated carbon breaks conjugation. Both
alternating bond patterns of benzene and pyridine check the distinction
between aromatic, heteroaromatic and OCL delocalization flags. Amide
and thioamide variants with and without N-methyl substitution exercise
the optional tautomeric convention. Element eligibility is checked as
an OCL convention. No general aromaticity model is inferred.

All six methods were replayed with the proposed expectations on the
pin, release 2026.12.2 and snapshot 4a80692d. Only the two named
reproductions failed. Each isolated fix removed its own failure. Both
together passed all six. This does not cover the small-ring count cap,
metal grids or general fused polycycles.

## ring-003 · documentation only

[RingModeTest](../validation/java/src/test/java/RingModeTest.java)
constructs four collections from pyridine with ring helpers already
prepared. Without aromaticity all six per-member flags are false, even
though all ring sizes are six. With aromaticity those flags are true.
In contrast, the two per-ring methods read separate arrays that are absent
when aromaticity is skipped. Both throw as documented. The proposed
Javadoc change for the six per-member methods produced a class identical
to the parent byte for byte. The example returned false twice on all
three unmodified builds, the documentation patch and the combined build.
