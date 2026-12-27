# Fingerprint containment

[FingerprintTreeTest](../validation/java/src/test/java/FingerprintTreeTest.java)
exercises the hyperspace `BitSetTree` factories and public node, iterator
and row classes. The test uses bit containment as a screening condition.
A match need not imply a chemical substructure match.

## Independent checks

For each of 64 queries and all 32 five-bit values, a row is expected
exactly when `(value & query) == query`. Row IDs run in reverse order.
The sixth bit is absent from all rows. The empty query matches every
row. The test checks membership, counts, iteration, first matching
node availability and universal inclusion. It does not prescribe a
random split or a particular order between subtrees. Other controls
cover the 63/64 word boundary, bit 127, byte order, empty input,
and zero and unit density.

## Six differences

| Finding | Pinned behavior | Proposed behavior |
| --- | --- | --- |
| bitsettree-001 | Duplicate fingerprints beyond the bin size try to split at bit −1. | Keep an oversized leaf when no tested bit divides it. Carry the trial budget into children. |
| bitsettree-002 | A leaf can return more rows than requested. | Count entries already in the destination and stop at the cap. |
| bitsettree-003 | A direct iterator read returns null. | Advance on demand and throw NoSuchElementException at exhaustion. |
| bitsettree-004 | Empty trees serialize but populated leaves fail on their row class. | Serialize rows and retain the IDs and bits. |
| bitsettree-005 | Only structure zero is read, even when the row has none. | Visit each declared structure and skip unavailable descriptors. |
| bitsettree-006 | A public node with an empty left child can accept every query containing its split bit. | Check the populated right child for the remaining bits too. |

The fifth proposal indexes existing long-array descriptors only.
Separate structures in a row must not have their bits combined.
Multiple hits can therefore carry the same row ID. A missing descriptor
still requires separate handling if exhaustive chemical recall is required.
The sixth case uses public setters. No empty branch was observed in
ordinary successful factory splits.

The six Java examples were run on the pin, 2026.12.2, 4a80692d,
each isolated correction and a combined build. As an extra local check,
100 sets of 150 rows were generated with Java Random seed 774 and
nextInt(128). With seven bits, bin size two and seven trials, the
combined build passed all 12,800 queries against a direct scan for
both direct iterator reads and a cap of four. Tree balance, latency
and serialization across library versions remain unverified.
