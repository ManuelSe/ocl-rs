# Paired model data and original row identity

## Evidence

`ModelPairTest` checks append order with two X columns and one Y column,
mutations on both sides of the append, signed truncation to integers,
list reconstruction, independent clones and sorting on the second response.
`ModelXY(Matrix, Matrix)` holds the supplied matrices. Its copy constructor,
`deepCopy` into a separate model, `getAsList` and `getDeepClone` copy data.
The basic append operation returns a plain model and has no file ID or class
label contract. Append tests use matching widths on both sides.

`ModelRowIdentityTest` uses four primary alcohols in the order propanol,
methanol, butanol and ethanol. For n carbons, the heavy atom count is n+1
and the nominal mass of CₙH₂ₙ₊₂O is 14n+18. The two response columns are
synthetic, 5+2n and n modulo 2. The latter creates ties for the stable sort.
Source IDs 720, 31, 921 and 85 identify records independently of row order.
The class labels are also synthetic. No experimental activity is implied.

One mass column is selected by an IntVec mask. A centered one-factor PLS
fit excluding ethanol must recover slope 1/7 and predict 9 for mass 46.
The tolerance of 1e-12 allows ordinary double precision rounding in this
exactly linear example. The pin gets the numeric answer right, but the
test subset identifies local row 3 instead of file record 85. The slope
and prediction are unchanged with the proposal.

## modelxy-001

The field comment for `liIndex` specifies the original file row. The pin
uses the current selection positions in nested subsets and drops
`liClassLabel`. Indexed targets can retain obsolete metadata. Sorting
without supplied indices produces repeated zero IDs. The two split helpers
discard all indices. A model created from just X and Y throws when cloned
because its optional index list is absent. Missing column tags cause a
second failure even with a populated index list.

The proposal applies a single row order to X, Y, indices and available class
labels. It uses local positions when the source has no supplied index list.
This makes the first subset's original positions available to subsequent
subsets. Ordered and shuffled splits use the same selection code. The tests
check all three nonempty split sizes with one ordered and eleven shuffled
partitions per size. No particular permutation or stratification is assumed.

- Duplicate selections must produce independent rows. With an in-place
  reversal the pin can overwrite later source rows. The proposed copy path
  detaches shared matrix objects before writing. Separately wrapped matrices
  sharing individual backing arrays are outside this check.
- The base target overload still checks for an exact row count. The
  class-labelled overload retains partial writes to a larger target.
  Trailing X/Y values and existing metadata stay in place, as do destination
  column tags. Tests cover all four combinations of present and absent
  metadata. Partial results use null entries for unavailable class labels.
  If no labels exist, the list stays null. Copy constructors preserve this
  distinction. A caller unboxing mixed labels must check for null.
- Consumers that need immediate positions must keep the selection vector.
  The source search found no internal reliance on missing IDs or class labels.
  In-tree regression paths consume matrix values. The Box-Cox training path
  constructs a tagged model with only X and Y populated. The controlled
  leave-out implementation and regression algorithms are unchanged.
  Empty matrices, incompatible widths and invalid indices were not assessed.

## Checks

- `Evidence` resolved 57 distinct signatures across 13 parameterless tests.
  These include the 12 ModelXY, 12 ModelXYIndex, five ModelXYClassLabel and
  three ModelXYColTags signatures plus both split methods.
- `Challenge` with assertions enabled passed all 13 tests on pin 8b796f0e
  twice, release fca222ea, PR parent 4a80692d and union27 on 1d7f6d4a.
  The tracked PIN branches retain the observations. Eight corrected
  expectations failed on the unchanged PR parent.
- The proposed patch applied without fuzz, compiled with
  `javac --release 8` and passed all 13 checks on each corrected build.
  The draft example ran before and after on each. The corrected pin passed
  92 earlier tests selected by
  `(Regression.*|PowerRegression|KnnOrder|LatentScore|Matrix.*)Test`.
  This pooled proposal awaits independent review.
