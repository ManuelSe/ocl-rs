# Stopped fragment generation

[FragmentCancellationTest](../validation/java/src/test/java/FragmentCancellationTest.java)
uses a fresh cache. Both a thread controller requesting an immediate stop
and a deadline of one millisecond after the epoch can stop the organizer
before its first conformation. Neighbours and symmetry helpers are
prepared and the ordinary hydrogens protected. The failure occurs with
fragment optimization both on and off.

On the pin, a null first result is inserted into the conformer list.
The strain loop then dereferences it. In contrast, later nulls already
end the loop. The public generator reproduces the same exception for
pentane. The optimizer never needs to score a null input.

For rigidfragment-005, return null if there is no first conformation.
ConformerGenerator.locateInitialFragments already checks for this
result and initialization returns false. No stopped result is cached.
Removing the stop from the same provider allows another search.
Uninterrupted cyclohexane controls check for populated results and
normalized weights. The 1e-12 allowance is for summing the calculated
double precision ratios. The test does not prescribe the number of
conformers or a change in how cached fragments are handled.

## Archive and indexing controls

[RigidArchiveTest](../validation/java/src/test/java/RigidArchiveTest.java)
parses the pinned ZIP as a sequence of key, count, coordinate lines and
weights. There are 23,664 unique keys and 30,814 coordinate records.
These are observations of the distributed data. No conformer is used
as the expected scientific geometry. The provider is checked for exact
key membership and identity on repeated loading into a private cache.
The global singleton is checked for identity only.

The test also compares entry ordering before and after a cache hit.
Three rotors with three choices each and eight subsets give 216 mask
and data comparisons. The indices are supplied in descending order.
Two disconnected atoms with deliberately reversed original indices
provide an independent check of base conformer placement.
