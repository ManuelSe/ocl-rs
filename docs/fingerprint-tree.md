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

## Result limits across multiple structures

[ReviewCandidateRows](../validation/differential/ReviewCandidateRows.java)
checks an interaction between the first two draft groups. In the source
fixture, row zero holds CCO and OCC, row one holds CCCO and row two
holds CCC and CO. For a CO fragment, a complete fingerprint scan
selects rows 0, 1 and 2. The parent misses row two. With both structures
indexed, row zero matches twice. With a strict cap of two entries the
result becomes `[0, 0]`, losing row one. This regression belongs to
the draft combination. It adds no pinned finding.

The proposed convention counts each ID once in `Node.filterRows` and
retains every matching entry in `collectSuperSetsWithRows`. The
[filter documentation](../upstream/openchemlib/src/main/java/com/actelion/research/chem/hyperspace/BitSetTree.java#L180)
names rows, while the collector names supersets.
[StructureSearch](../upstream/openchemlib/src/main/java/com/actelion/research/chem/StructureSearch.java#L317)
stops at the first matching structure per row. There is no explicit
uniqueness guarantee in the original filter and no production caller in
the pinned library that settles this question. Direct callers who assign
one ID to multiple entries would see a change too. The row policy needs
maintainer review.

One hash set per filter call records IDs after a successful containment
test, across both branches. The first matching entry defines traversal
order. No sorting or bitwise union of structures is needed. This adds
expected constant work per match and space proportional to the distinct
rows returned. No performance threshold was tested.

### Reproduction

With JDK 21, set `JAR` to the library being examined. The diagnostic
prints mismatch counts. Use `require` for a strict candidate check and
`require-serialized` to repeat it with a serialized and reloaded
source tree when the serialization change is present.

```sh
out=$(mktemp -d)
javac -d "$out" -cp "$JAR" validation/differential/ReviewCandidateRows.java
java -Xmx256m -cp "$out:$JAR" ReviewCandidateRows
java -Xmx256m -cp "$out:$JAR" ReviewCandidateRows require
java -Xmx256m -cp "$out:$JAR" ReviewCandidateRows require-serialized
```

Two of seven entry masks vary over all four-bit values. All 16 queries
are tested with limits zero through eight in a single leaf and in a
manually partitioned tree with the same ID on both sides. A linear
integer scan in left-then-right order predicts entries and distinct
rows separately. This fixes the topology for comparison without
assuming a particular factory split. Each output has 73,728 comparisons.
Another 36 compare the source factory with a direct word scan over
fragment fingerprints for CO, CCO, C=O and CN. The descriptor values
are inputs to that scan. It measures filtering. Independent descriptor
verification and chemical match accuracy are outside its scope.

### Mismatches against the proposed convention

All subsets of four changes were built as Java 8 class overlays on
4a80692d. Group A covers 001, 005 and 006, group B covers 002 and 003.
D denotes the supplemental distinct-row change. Adding serialization
004 to any row in the table left the counts unchanged.

| Changes | Distinct row IDs | Structure entries | Source queries |
| --- | ---: | ---: | ---: |
| Parent | 39,964 | 19,941 | 9 |
| A | 39,964 | 19,941 | 17 |
| B | 25,318 | 0 | 6 |
| A + B | 25,318 | 0 | 14 |
| D | 12,881 | 19,941 | 9 |
| A + D | 12,881 | 19,941 | 4 |
| B + D | 0 | 0 | 6 |
| A + B + D | 0 | 0 | 0 |

The pin and 2026.12.2 matched the parent counts. The combined review
build at 2ba8283b8 reproduced the A + B row. At 8f2bf64f7, both strict
runs passed, including a separate 200,000-entry leaf with each of
100,000 IDs repeated twice. This is a same-build serialization check.
Cross-version compatibility remains open. The differential probe
is separate from the existing JUnit suite and API mapping.
