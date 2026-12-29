# Regression trees and forests

These checks cover the bundled Smile regression code, including the OCL
RandomForestRegression call path with three predictors. They make no claim
about other Smile versions. The wrapper explicitly defines a minimum of
three split variables. Its policy for narrower input remains outside scope.

## Splits and fitted responses

[TreeSplitTest](../validation/java/src/test/java/TreeSplitTest.java) uses sorted
x = 0…7 and responses (0, 0, 4, 4, 10, 10, 11, 11). Exhaustive residual
sums over all cuts with two rows per side select 3.5. With three leaves
the left branch can remove 16 units of squared error and the right can
remove 1. The initial loss of 161.5 should fall to 1. The correct split
sequence is invariant under translating the response.

**smiletree-001**. At the original location the pin splits the right branch,
leaving loss 16 and reporting gain 899. A temporary node contributes zero
in place of the parent mean. The proposed gain is the count product divided
by total count times the squared child mean difference. No subtraction of
two large squared responses is required. Changes to tie rounding and to
scores with partial monotonic penalties are possible. Both signs of a full
penalty are checked. Nominal and sparse split gains of 16 and 81 respectively
are missing on the pin.

In sparse binary data only ID 2 qualifies for the two-row minimum. The
active-ID lists (0,2) and (2) should both receive 8. A positional lookup
gives −1 on the former and reversing rows can make training throw. The
checks also exercise empty lists, inferred feature count, callback masks,
graph export and prediction after serialization. The proposal scans active
IDs for membership. Existing sparse models can give different predictions.
Rebuilding is needed to recover incorrectly trained partitions and old gains.

## Forest composition and scoring

[ForestCompositionTest](../validation/java/src/test/java/ForestCompositionTest.java)
combines one stump with leaf means (−2,2) and two with (4,8). With targets
(2,6), cumulative RMSE is 4, 1 and 0. Bias has the opposite sign. The same
results hold after serialization. In these fixtures sampling without replacement
at 0.99 rounds to all four rows. Bootstrap controls have constant responses.

**smileforest-001**. Sampling five of six rows leaves one observation out.
The two groups have responses (−3,1,2) and (7,11,12). The affected leaf mean
identifies the omitted response by subtracting twice that mean from the
original group total. Therefore the absolute held-out residual is the exact
RMSE. The pin also counts training rows sent to the left branch. The test
checks the corresponding residual formula for every possible draw to 1e−12,
allowing for the square root. No specific random choice is required. Trimming
three identical trees to one should reduce importance from 48 to 16. The
original training error remains historical after trimming. Per-row scores
needed to recompute it are unavailable.

## Defaults and compatibility

[TreeDefaultsTest](../validation/java/src/test/java/TreeDefaultsTest.java)
checks explicit settings separately from **smiletrainer-001**. The default
tree trainer supplies an invalid minimum of 1 and the forest trainer passes
an unresolved −1 feature count. Integer division gives zero features for
one or two predictors in the convenience constructor. The proposed defaults
follow existing constructor conventions of five rows per leaf and one third
of the predictor count, with at least one predictor.

JUnit Console passed 8/8 twice on 8b796f0e and 8/8 each on 2026.12.2,
4a80692d and union26. Switching to corrected expectations failed only
the designated method in each suite on pin, parent and union26. Each
isolated Java 8 patch passed its suite. All 11 corrected tests including
RegressionValidationTest passed together. All eight negative controls failed
as intended. The three examples reproduced on parent and isolated fixes.
All six patch orders produced identical source. The pin and proposed build
could each read both versions of a sparse tree and forest. The sparse reader
applied its own lookup semantics. Serialization IDs remained unchanged.

A single-thread sweep with Smile seeds 1…128 covered every omission. All
128 errors disagreed before the forest correction and matched afterward.
An additional comparison used Java Random(125), 100 matrices of 48 rows by
four columns of uniform values scaled by 100, and response 0.5x₀ − x₁ + 3x₃.
Each three-tree forest used bootstrap sampling, two candidate variables,
minimum leaf size two and Smile seed 524 plus the zero-based matrix number.
The default and diagnostic patches each preserved all 200 explicit prediction
arrays. Correcting the gain preserved all 100 two-leaf arrays and changed
all 100 six-leaf arrays. Later random choices can depend on the changed
growth path. This material retraining effect needs separate review.

## Ensuring an empty out-of-bag set

On the pin, a split can modify the sample counts even when every
training row was selected. The existing split stumps therefore do
not reliably cover an empty out-of-bag set. The two constructors using
bootstrap sampling can draw all four rows by chance. At line 576 of
RandomForest the hosted run for 78abaea reached both branches and the
local run reached one.

The new constructor control uses four identical feature vectors and
responses 1, 3, 5 and 7. Drawing without replacement at 0.99 selects
all four. No split is possible. The predicted leaf mean must be four
and the error accessor returns its empty-set sentinel zero. In a
single-worker diagnostic with seeds 0 through 29, the existing forest
class tests reached one branch in every trial. Adding the unsplittable
fixture reached both each time. This change does not alter the
expected failure for the leaking split.
