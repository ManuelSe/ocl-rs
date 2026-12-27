# IntVec storage, ordering and interchange

[IntWordsTest](../validation/java/src/test/java/IntWordsTest.java) covers
[IntVec](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/util/datamodel/IntVec.java)
using hand-packed words, Java byte buffers and signed integer examples.
Run `python3 scripts/project.py test-java` after central registration.
The 19 cases preserve the pin in the tracked test. Independent corrected
assertions are kept separately pending review. The earlier negative bit
index finding bit-index-001 is outside these changes.

## Conventions and controls

* Input bit zero addresses the low bit of the last word. Pack fields of
  widths 1 through 32 at selected resolutions across word boundaries.
  Check the boolean and binary int constructors, static and instance
  access, resolution extraction, packed ranges, OR, AND and dense text.
  `getBitWise` follows bit indexing. `toDoubleBitWise` walks words in
  storage order with the low bit first in each.
* Indexed byte access starts at the high byte of the first word.
  `getByteVec` and `getInt` use little-endian bytes within each word.
  Check against both explicit byte orders, all 256 values in eight
  positions, unsigned lane expansion, masks and multiword updates.
* Constructors copy input arrays. `get` and `toArray` expose live
  storage. Recompute the hash explicitly after editing through an
  alias. Hash checks compare equal content and the one-word identity
  rule. They do not require different contents to have different hashes.
* Check integer division, truncation, signed word ordering and scalar
  and elementwise arithmetic. Random setters use zero range. Normalizing
  a unit vector preserves it. General integer normalization and random
  distributions have no inferred contract here.
* Decimal text, hexadecimal and dense binary displays have distinct
  formats. Read decimal rows including apostrophes and fractions, check
  the size/hash/words record independently of the display, and retain
  the order and number of dense rows including zero-word inputs.

## Findings awaiting review

| ID | Test | Observation and proposed correction |
| --- | --- | --- |
| intvec-001 | `allBits` | The mask 0xFFFFF sets twenty of 32 positions and clears the sign bit. Fill each word with −1. |
| intvec-002 | `signedByte` | A signed byte or subtraction underflow can overwrite earlier lanes. Limit the input to eight bits before shifting. |
| intvec-003 | `incrementCarry` | Incrementing 255 sets a neighbor bit. Constrain the wrapped result to its original position. |
| intvec-004 | `hashAfterMutation` | Copy, reduction and resize can leave a cached hash for the old words. Invalidate it like set and clear. |
| intvec-005 | `prefixOrder` | Comparing a prefix reports equality and reversing the operands throws. Compare common words then lengths. |
| intvec-006 | `equalsOther` | Null or unrelated operands throw. Guard the cast and keep same-type equality unchanged. |
| intvec-007 | `unpackedFlag` | The boolean constructor always packs, even when false. Use ordinary word copy when binary input is disabled. |
| intvec-008 | `lastEmpty` | A final empty vector is lost. Terminate an empty final line while keeping the empty list and other last lines unchanged. |
| intvec-009 | `localizedWire` | Localized decimal words cannot be read from UTF-8 by the byte-oriented reader. Write decimal integers directly and retain localized display output. |

## Compatibility and evidence

The copy changes preserve the hash algorithm, the public array aliases
and the wire layout. A stale hash already written to a file remains
unrecoverable without recomputation. Hash keys must remain stable while
in a collection. Callers relying on packing with a false flag need
to switch to true. No such caller was found in pinned production code.
The upper limit of the bit-size helper is ambiguous where rounded
capacity exceeds the signed bit count. No change is proposed there.

An additional combined-build check exercised all 65,536 ordered byte
pairs in alternating lanes. All pairs of 63 vectors of lengths 0–5
over −1 and +1 were ordered against signed array comparison. Every
vector was serialized and parsed under five locale settings. Focused
JaCoCo on the pin reached 92/120 methods, 540/754 lines and 192/257
branches, leaving the numeric and score routines for separate checks.

Pin 8b796f0e, release 2026.12.2 (fca222ea) and snapshot 4a80692d ran
the original, each isolated change and the combined build under both
expectation sets. Each isolated change shifted only its named case.
Reversing patch order produced identical source. The nine Java 8
examples ran before and after individual and combined fixes on all
three builds. Local `python3 scripts/project.py verify` passed with
temporary inventory and review input updates, 812 tests and 119 prior
differences before central registration. Rust remains blocked.
