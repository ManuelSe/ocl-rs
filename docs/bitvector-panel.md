# Bit vectors and count similarities

[BitVectorAuditTest](../validation/java/src/test/java/BitVectorAuditTest.java)
and [VectorSimilarityAuditTest](../validation/java/src/test/java/VectorSimilarityAuditTest.java)
use artificial keys and counts. Run `python3 scripts/project.py test-java`
on pin 8b796f0e after integration. No chemical accuracy is inferred from
these encoding and arithmetic checks.

## Binary keys

- Write and clear each of 512 offsets twice. BitUtils numbers words
  forwards and IntVec instance methods number them backwards. Both
  start with the low bit inside the addressed word. Check raw signed
  words, indices, population, dense expansion and copy independence.
  For long population counts, check all 65,536 possible 16-bit fields
  in each of the four positions, and each complement, by repeated
  division and remainder.
- FFP512 version 1.2.1 places the first key at the high bit of the first
  word. Select every subset of six fixed disjoint key groups of sizes
  1 through 6 spanning sign and word boundaries. Check all 64 encodings
  against uppercase Java hex formatting and compare compact encoding
  across int and long handlers. Two truncated hex lengths must fail.
- For all 4,096 ordered pairs, derive overlap and union by set operations.
  Binary Tanimoto is intersection size divided by union size. Cosine
  divides intersection size by the square root of the product of the two
  set sizes. Match Java binary32 division including rounding the cosine
  denominator, and binary64 for IntVec. Empty union gives NaN in the raw
  search and FFP handlers, but IntVec gives zero. Empty support on either
  side gives NaN for cosine. Null or zero-length handler input has its
  own failure sentinel. Check operands for changes after all comparisons.

## bit-index-001 · Negative indices

[BitUtils](../upstream/openchemlib/src/main/java/com/actelion/research/util/BitUtils.java)
and [IntVec](../upstream/openchemlib/src/main/java/com/actelion/research/util/datamodel/IntVec.java)
only check the upper bound of the quotient. Both validate −1 for one
word. Java rounds −1/32 to zero, and the masked shift distance is 31.
A guarded write can therefore change a valid bit. At −32 the guard
still accepts the index but access throws. The encoder call sites use
nonnegative counters. No negative indexing convention explains both
outcomes. No incorrect encoded molecule is asserted.

The proposed change checks the original index against zero, keeping
the quotient upper bound to avoid overflowing a length multiplication.
The accessors are unchanged. Seven negative offsets include the minimum
int. Control arrays have 0–32 words and include the first invalid bit.

## similarity-001 · Count products

For [VectorSimilarity](../upstream/openchemlib/src/main/java/com/actelion/research/calc/VectorSimilarity.java)
the int entries are numerical counts. Write the similarity as
a·b / (a·b + ‖a−b‖²). Multiplying both vectors by the same nonzero
factor preserves it. In one dimension, 4 and 1 give 4/13. Scaling
both by 16,384 makes the first square 2³², wrapping it to zero before
conversion to double. The result is −4/3. Self-comparison gives NaN.
The float and double overloads agree with 4/13 for these exact powers
of two. Convert an integer operand to double before multiplication.

Control 100 pairs from [i, 4−i] and [j, 4−j] with i and j from 0 to 4
and scales 1, 37, 4,096 and 11,585. Exact long arithmetic gives the
denominator independently. The min/max reference depends on |i−j|.
The zero-vector ratio remains undefined. No internal count-vector caller
was identified. Large floating-point inputs are outside this check.

## Local challenges

All eight methods passed twice on the pin, then on 24c640de and 45b1a43f.
For each proposed correction the corresponding corrected assertion failed
alone before patching and passed with the affected classes compiled using
`javac --release 8` and placed ahead of each JAR. No tests were skipped.

A separate scratch challenge on 45b1a43f checked offsets −1,025 through
1,025 for 0–32 words. Each validator disagreed 33,794 times before the
patch and zero afterwards. Java Random seed 57192 generated 10,000
eight-entry vector pairs. For each position draw a then b via nextInt(1024).
Multiply both vectors by 2 raised to nextInt(21) after checking the original
score. All unscaled pairs agreed. Scaling changed 7,127 scores on the
original build and zero after correction. Applying either patch alone
left the other's failure counts unchanged.
