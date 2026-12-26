# Ordered keys in canonical labels and connectivity

[OrderedKeysAuditTest](../validation/java/src/test/java/OrderedKeysAuditTest.java)
covers two dependency-free utilities on OpenChemLib
`8b796f0e9e24d0e216baf42419806ed62f863ccf`. Run
`python3 scripts/project.py test-java` after setup.

- [SortedStringList](../upstream/openchemlib/src/main/java/com/actelion/research/chem/SortedStringList.java)
  orders [custom atom labels](../upstream/openchemlib/src/main/java/com/actelion/research/chem/Canonizer.java#L785).
  [Reactor](../upstream/openchemlib/src/main/java/com/actelion/research/chem/reaction/Reactor.java#L430)
  uses the duplicate return value −1 from `addString` to flag repeated products.
- [SortedList](../upstream/openchemlib/src/main/java/com/actelion/research/util/SortedList.java)
  defaults to natural order. [MMCIFParser](../upstream/openchemlib/src/main/java/com/actelion/research/chem/io/pdb/mmcif/MMCIFParser.java#L155)
  supplies comparators for connection arrays and atom records. Comparator equality
  retains the first object. A duplicate returns its existing position from `add`
  and false from `addIfNew`.

## Independent rank calculation

Insert 2 × (17i mod 65) for i from 0 through 64. Since 17 and 65 are
coprime, every even key from 0 to 128 occurs once. Pair each key with the
single UTF-16 code unit 33 + key. At each size from 0 through 65, query
−1 through 129, giving 8,646 probes per class. Odd keys ensure a miss in
every interior gap. Include sizes on both sides of each power of two through 64.

Count occupied positions strictly below the probe to obtain rank r.
A hit has index r and a miss has index −1. The generic list's
`getIndexOrInsertIndex` encodes a miss as −1 − r.
`getIndexBelowEqual` returns r and `getIndexAboveEqual` adds one only on a hit.
All comparisons are exact.

Other controls reverse insertion order, distinguish composed and decomposed
text, and put U+10000 before U+E000 by UTF-16 order. Array keys use the JDK
lexicographic comparator. Check prefixes, reversed endpoints, cloned keys,
shallow array export, removal, invalid indices, null insertion into a populated
natural-order list and reuse after clearing. Equal lists use the typed
`equals` overloads with matching order conventions. Serialization, inconsistent
comparators, mutation of stored keys and chemical correctness of consumers
remain outside this panel.

## Focused evidence

Two fresh JDK 21 JVMs with assertions enabled passed all four tests without
skips. A separate JaCoCo 0.8.13 run of this panel covered 65/65 lines and
40/40 branches of SortedStringList and 68/68 lines and 46/46 branches of
SortedList. These are class counters.

Two temporary source mutations were compiled separately ahead of the pinned
JAR. Each failed only the rank sweep. Returning the hit index unchanged in
`getIndexAboveEqual` gave 0 where 1 was required. Returning the existing
index on a duplicate in `addString` gave 0 where −1 was required. These local
controls are separate from the repository mutation report.
