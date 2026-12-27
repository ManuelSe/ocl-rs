# ByteVec bit semantics and value identity

[ByteVectorTest](../validation/java/src/test/java/ByteVectorTest.java)
exercises [ByteVec](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/util/datamodel/ByteVec.java).
Run `python3 scripts/project.py test-java` after central registration.
The 18 cases preserve the pin's Java observations. The corrected
expectations and six proposed changes remain separate pending review.

## Controls

* Count bits independently by division and remainder over 0–255.
  For each of the 65,536 ordered pairs, compare the ratio of shared
  positions to occupied positions. Keep the existing score of zero
  when no bits are shared. Check both binary formats at every byte.
* Numeric operations use signed bytes. Exercise narrowing after addition,
  subtraction, multiplication and division. Distinguish the numeric
  Tanimoto coefficient and inverse from bitwise Tanimoto. Check both
  direct calls and metric dispatch. The cosine method requires unit
  vectors. Use parallel axes with opposite signs and orthogonal axes.
  Preserve the square root in the block method and sum of absolute cubes.
* The int-array constructor uses little-endian words. Static integer,
  long and double array conversion uses big-endian bytes. Explicit byte
  buffers check both conventions, signed zero, infinity and a raw NaN
  payload. Check reversal, reduction, lengths, signed comparison and
  defensive constructor copies. Both array getters return live data.
* Read and write only synthetic Java objects. Check copy independence,
  equality, sets and round trips. The mutable vectors are changed before
  insertion. Editing a key already held by a hash table remains unsafe.
* Run alternate default charsets and seeded generator checks in isolated
  child JVMs. The parent formatter locale is restored under a lock.
  Check an ASCII IDCode with an explicit stereocenter as well as
  accented, Greek and supplementary characters.

## Findings

| ID | Test | Observation and proposed correction |
| --- | --- | --- |
| bytevec-001 | `signedBits` | A byte with value 0x80 contributes 25 bits after sign extension. Mask to eight positions for population, intersection and union. High-bit inputs can receive different similarities. |
| bytevec-002 | `signedDisplay` | A negative byte occupies 32 digits. Mask before formatting to restore width eight in both layouts. The spaced output keeps its trailing space. |
| bytevec-003 | `equalKeys` | Identical bytes can have unequal cached hashes and be treated as different keys. Compare contents and bypass caching after exposure or invalidation. |
| bytevec-004 | `foreignEquality` | Null and unrelated objects throw. Guard the cast with an instance check. |
| bytevec-005 | `textRoundTrip` | Casting signed bytes to characters cannot reconstruct UTF-8. Encode, append and decode with UTF-8. Non-ASCII legacy data in another charset needs its original decoder. |
| bytevec-006 | `seededRange` | Seed 0 gives 10 for bounds 2 and 6. Drawing with width 255 throws. Keep the range in an int and add only the minimum to the bounded draw. |

The range convention follows the existing `nextInt(max - min)` upper
bound and the analogous scaling in DoubleVec. Positive intervals are
half-open. Seeded outputs change for widths above one. A separate
seed-131 comparison against `min + Random.nextInt(max - min)` checked
nine draws from all 32,640 signed-byte intervals on each combined build
with both UTF-8 and US-ASCII defaults. No distributional quality
claim is made.

## Hash consistency and serialization

The size constructor and indexed setter use −1, int-array construction
leaves the field at zero and append retains the prior hash. Edits through
an array reference can happen even after later mutator calls. The
candidate keeps the existing −1 marker to disable caching for that
instance, including after `get()` or `toArray()` exposes the array.
A legitimate hash of −1 still works and is recomputed. Unmodified
string keys retain their cached value. No field is added.

On each build, six synthetic vectors were serialized, including an
aliased array. Five compared unequal to fresh copies when the original
writer and reader were paired. An old stream read with the correction
produced six matches. The new writer stores a current hash in the
existing field. Both readers accepted the new streams and all six
matched. The corrected reader also tracked further changes through the
shared deserialized array. The serial version and hash function are
unchanged. Charset migration is a separate issue.

## Lookup cost

A local Java 21 comparison used one thread, 1,024 distinct ASCII keys
with four-digit suffixes and 131,072 successful ConcurrentHashMap
lookups per round. The lookup index was `(i * 1031) & 1023`. A separate
equal key was used for lookup. Each trial checked the sum of returned
indices. Two forks in reverse order used 14 warm-up and nine measured
rounds each, a 128 MiB heap, one active processor, batch compilation
and tiered compilation disabled. Numbers are median thread CPU ns per
lookup over 18 samples. Parentheses give the observed range.

| Reused key | Pin | Existing marker | New flag | Always recompute |
| --- | --- | --- | --- | --- |
| 16 bytes | 30.5 (19–36) | 25.3 (17–33) | 21.9 (19–31) | 62.6 (48–67) |
| 96 bytes | 83.7 (69–85) | 81.6 (71–86) | 86.2 (70–90) | 191.9 (181–213) |

After accessing the live array, the 96-byte median rose to 193.2 ns
with the marker and 181.1 ns with the flag. The pin took 75.9 ns but
could miss edits. When a fresh 96-byte key was built on each lookup,
medians ranged from 207.8 to 216.6 ns with 136 allocated bytes per
operation. Reused keys had zero measured allocation. An initial trial
with asynchronous compilation was noisy. These observations informed
the cache choice and are specific to the workload and shared machine.
The standard `doctor` and `benchmark-java` checks also passed.

## Verification

Pin 8b796f0e, release 2026.12.2 (fca222ea) and snapshot 4a80692d ran both
sets of assertions against original, isolated and combined builds.
Only the named case moved for each isolated change and reversed patch
order produced identical sources. Each of six Java 8 examples was
executed on the original, isolated and combined builds.

Eight synthetic IDCodes retained their graph identity after string,
map and parser round trips under both charset settings. With two workers
the parallel exhaustive MCS generator returned the same four IDs for
ethanol, ethylamine and propane before and after all corrections on
every build. The structures were the three inputs and the shared
two-carbon fragment. The first probe used the convenience ID getter,
which can return null on coordinate-free results as documented by
[StereoMolecule](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/StereoMolecule.java#L376-L389).
The comparison was repeated using an explicit Canonizer.

Focused JaCoCo 0.8.13 including the isolated JVMs reached all 63
methods, 314 lines and 120 branches on the pin. This measures execution
of the class and does not certify its scientific correctness.

Both local `python3 scripts/project.py verify` runs passed, including
the repeat after adding unequal indexed values and zero-length random
lists as controls. Temporary registration covered 847 tests and 119
prior differences before central integration. Rust remains blocked.
