# Integer vector changes in combination

[ReviewIntVec](../validation/differential/ReviewIntVec.java) exercises
construction, mutation and scoring through the public API. The
[storage](int-words.md), [buffer](integer-buffer.md) and
[score](int-scores.md) tests cover the individual changes.

## Review boundaries

Five draft revisions were applied to 4a80692d. All 31 nonempty
subsets produced identical trees in forward and reverse order and
compiled with Java 8 language and API checks. The unchanged parent
was the 32nd configuration.

| Change | Revision | Suggested review |
| --- | --- | --- |
| intvec-007 | 15aa9d6c | Unpacked input and counts |
| intvec-group-004 | 29a70435 | Unpacked input and counts |
| intvec-group-010 | bc6d15f0 | Unpacked input and counts |
| intarray-group-002 | 7bdabae0 | Packed writes and comparisons |
| intvec-group-014 | 95c842c4 | Packed writes and comparisons |

Keep the two text formats in their existing review. Neither is used in
these paths. These checks exercise possible callers of the public API.
No production call from the pinned FFP512 handler into the changed
IntVec score methods was identified. The reported frequency of failures
in these deliberately selected inputs cannot estimate real-world impact.

## Unpacked input and counts

For each ordered pair of eight magnitudes from 0 to 131072, append a
second component of 3 on the left and 5 on the right. Derive squared
lengths and dot products from integer arithmetic before division. Read
the left operand with binary packing disabled, copy it over a different
key and compare content, hash, ordering, cosine, norm and Tanimoto.
All 64 paths passed with the three word changes. Each omission caused
64 failures. For example, 65536 as a single word was rejected by the
old constructor. After changing the constructor alone, copying the
result over a zero vector left the cached hash at zero. Its reported
norm was also zero because its square overflowed. These observations
have different causes and can be corrected independently.

## Packed writes and comparisons

Use two words, eight byte positions, every byte value and five comparison
values (0, 1, 127, 128, 255). Use a nonzero count in the other word.
Pack the oracle bytes with a big-endian ByteBuffer. Calculate the dot
product, inverse Tanimoto and missing-count fraction from unsigned
values. Require both the packed key and its scores to agree. Increment
the selected byte through the exposed array, explicitly refresh the
hash and check the wrapped byte and scores again.

| Changes applied | Wrong after signed byte write | Wrong after subsequent increment |
| --- | ---: | ---: |
| Neither | 5,630 | 5,630 |
| Writes only | 1,790 | 1,790 |
| Scores only | 3,840 | 3,840 |
| Both | 0 | 0 |

Each column contains 10,240 trials per configuration. Other changes
did not affect the counts. For example, write 255 in byte zero and
(byte)128 in byte two of an empty word. Its byte dot product with
0x01010100 should be 255 + 0 + 128 = 383. The unchanged parent gives
382 because the wrongly filled second byte partly offsets the negative
top byte. Fixing writes alone gives 127. Fixing scores alone gives 638.
Both changes give 383.

## Descriptor controls

Use the FFP512 words from 16 small molecules as inputs, without
assuming which keys belong to each molecule. Count membership,
intersection, union and missing query bits by visiting each of 512
positions. All 256 ordered pairs matched the expected handler score
and IntVec binary overlap on every build. The independent check of
the true binary constructor also passed. A different path reads the
existing words with binary packing disabled, copies them, grows the
array, reduces to the original positions and measures the query
deficit. All 256 paths passed with intvec-007, intvec-group-004 and
intvec-group-014 together. Each omission left all 256 paths failing.
A failure here does not imply that ordinary FFP512 similarities changed.

## Reproduction

Supply the tested JAR as CP. For subsets, place the compiled changed
classes ahead of the parent JAR. Use JDK 21 for the probe.

```sh
out=$(mktemp -d)
javac -proc:none -cp "$CP" -d "$out" validation/differential/ReviewIntVec.java
java -ea -cp "$out:$CP" ReviewIntVec observe
java -ea -cp "$out:$CP" ReviewIntVec
```

The first invocation reports mismatches and totals. The second exits
nonzero on any mismatch. The pin (two runs), release 2026.12.2 and
unchanged parent produced identical counts. Strict mode rejected the
parent and passed on both the five changes together and aggregate tree
84514cff. No baseline was changed.

A separate JUnit replay used IntScoresTest, IntWordsTest except
lastEmpty and localizedWire, and fullWords and wordControls from
IntegerBufferTest. Each of 35 builds (the 32 configurations, pin,
release and aggregate) was tested twice, using the tracked expectations
and the corresponding independent corrections in temporary sources.
For each of the 16 changed assertions the observed result switched
exactly when its draft was present. The other 20 cases passed throughout.
All 2,520 individual outcomes were checked by method name.
