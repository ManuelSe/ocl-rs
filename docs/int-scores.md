# IntVec count, byte and bit scores

[IntScoresTest](../validation/java/src/test/java/IntScoresTest.java)
checks 17 cases on [IntVec](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/util/datamodel/IntVec.java).
Run `python3 scripts/project.py test-java` after central registration.
The tests distinguish the pinned observations from the proposed
expectations. Eight changes await review. They affect scores and
leave stored vector bytes alone. Any affected thresholds or rankings
in external applications warrant review.

## Independent expectations

* Count Tanimoto is the dot product divided by the sum of the dot
  product and squared distance. Common scaling preserves this ratio.
  With vectors (3,4,0) and (1,2,2), the dot product is 11 and the
  squared distance 12. An all-zero pair gives NaN.
* Unit vectors in opposite directions have cosine −1. Identical
  nonzero vectors have cosine 1. Zero-length inputs preserve NaN.
  Euclidean norm and distance follow a 3–4–5 triangle. The fast
  distance returns the square and retains its unequal-length check.
* Packed counts are unsigned. A common permutation of byte lanes must
  preserve their products, missing-count fractions and inverse
  Tanimoto scores. Byte overlap divides summed minima by summed maxima
  with a binary32 final result.
* Binary Tanimoto uses intersection over union and yields zero when no
  bit is shared. The corresponding distance is its complement. Binary
  Euclidean distance is the square root of the symmetric difference
  population. A query deficit counts bits present only in the query,
  divided by its population. Zero-word padding of a nonempty query
  changes neither count.

## Findings

| ID | Test | Observation and proposed correction |
| --- | --- | --- |
| intvec-010 | `wideSquares` | A component of 65536 contributes zero to a squared norm or Euclidean distance. Widen before subtraction or squaring. |
| intvec-011 | `wideProducts` | The count similarity of 65536 and 32768 is −2/3. Widen a factor before multiplication in both dot products to recover 2/3. |
| intvec-012 | `cosineDirection` | The extra square root of the dot product yields NaN on opposite unit directions. Use a signed dot product with widened terms. |
| intvec-013 | `wideDeltas` | Signed endpoints appear one unit apart and a cube can be negative after absolute value. Widen before subtraction. Preserve the block method's existing square root and the sum of absolute cubes. |
| intvec-014 | `unsignedProducts` | Counts 255 and 1 give a product of −1 in the high byte. Use a logical shift to obtain 255, consistent with the other positions. |
| intvec-015 | `unsignedQuery` | A fully covered query can have a deficit of 2. Read both high bytes as unsigned. |
| intvec-016 | `queryPopulation` | One missing bit of four can give 1/6 or NaN depending on word boundaries. Aggregate population counts before division. A completely empty query retains NaN. |
| intvec-017 | `overlapRounding` | After 2²⁴ shared counts, adding 64 individual counts to the denominator can have no effect. Keep exact long totals through accumulation and round only the ratio to float. |

## Migration and limits

The cosine correction affects ordinary vectors even in the absence of
overflow. The population correction can affect every multiword search
with uneven populations. To quantify this on small synthetic inputs,
enumerate query masks 1–255 against bases 0–255. Store the low and high
four bits in separate words. Against the documented count ratio, 34,624
of 65,280 original outputs differed at finite precision and 7,680 more
were NaN. Every corrected result agreed exactly. These counts describe
the selected synthetic cases only.

Two additional methods retain their observed Java behavior.
`getScoreFracBitsInCommonBitWise` and `getScoreFracBitsCommonQuery`
return one minus the mean of per-word fractions, with an empty word
contributing zero to the mean. Two identical inputs (0,1) therefore
score 0.5. The comments describe common-bit ratios. The disagreement
includes score direction and the treatment of empty words. No external
call in the pinned tree resolved whether these should represent
similarity or distance. Reversing order could change user rankings,
so both remain open contract questions. No inference of chemical
performance or fitted thresholds is made.

## Evidence

The original, individual and combined builds ran with both expectation
sets on pin 8b796f0e, release 2026.12.2 (fca222ea) and snapshot 4a80692d.
Every isolated change shifted only its named test. All 17 changes
including [word storage](int-words.md) applied in either order with
identical sources. Both corrected suites together passed 36/36 per
build. Focused JaCoCo 0.8.13 covered 120/120 methods, 740/754 lines
and 251/257 branches on the pin.

The combined checks included all 65,536 ordered byte pairs at each
of four positions. A further 10,000 pairs of six nonnegative integer
components below one million used Java Random seed 125. Independent
long sums checked products and distances within exact integer range.
Direct per-bit enumeration checked query deficits. All comparisons
passed on all three builds.

All eight Java 8 examples produced their reported outputs on each
original, isolated and combined score build. Local
`python3 scripts/project.py verify` passed with temporary registration,
829 tests and 119 prior differences before central registration.
Rust remains blocked.
