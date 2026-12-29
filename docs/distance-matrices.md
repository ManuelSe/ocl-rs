# Distance matrices, spanning trees and linkage

These tests cover two storage conventions. Smile reads lower triangular
proximities. The OCL spanning tree constructor specifies upper triangular
adjacency with NaN for missing edges. The pin observations are selected by
`PIN = true`. Each proposed correction remains pending independent review.

## Pairwise distances

[EuclideanPairsTest](../validation/java/src/test/java/EuclideanPairsTest.java)
uses points (5 + 3t, −2 + 4t) for seven repeated values of t. A step of
one unit in t gives Euclidean separation 5 and squared separation 25.
Both are exact at the tested scales. Direct controls include perpendicular
and opposing vectors, counted-feature Jaccard similarity, triangle areas
and RMSE from residuals with squared sum 25 across four observations.

**smilepdist-001.** At 99 rows and below the serial path returns ordinary
distances and writes the upper triangle regardless of flags. It also writes
out of bounds on lower triangular arrays. Both flags work from 100 rows.
Use the existing distance task with a single stride for the serial case.
Neither parallel scheduling nor the default full Euclidean output changes.
All four options are tested at 2, 7, 99, 100 and 101 rows. A negative marker
distinguishes overwritten upper cells even for coincident points.

## Minimum spanning trees

[EdgeTreeTest](../validation/java/src/test/java/EdgeTreeTest.java) enumerates
all 4⁶ assignments of missing, −2, 0 and 3 to the six edges of four labelled
vertices. Every three-edge subset is checked by reachability, and the
least cost among spanning subsets is the independent optimum. There are
16, 15, 6 and 1 connected simple graphs with three through six edges.
Allowing three weights per present edge gives 3,834 connected cases.
Equal-cost trees may have different edges. Symmetry, membership of every
edge in the input, connectivity, total cost and unchanged input are checked.

**spanningtree-001.** For edges 01 = 2, 02 = 3 and 12 = 1 the pin starts
with edge 12 and searches for vertex zero in the lower triangle. When
those unused entries are NaN the total is 1. With 42 there the total is
43. Both layouts should cost 3. Reading and recording each edge in upper
index order preserves symmetric input. ObjectiveBlurFlexophoreHardMatchUncovered
builds symmetric relative distance and mapping matrices. No change to its
coverage score is inferred. Disconnected inputs have no spanning tree and
no new forest policy is proposed.

## Hierarchical merging

[LinkageDistancesTest](../validation/java/src/test/java/LinkageDistancesTest.java)
uses points 0, 6, 2 and 14 in that row order. The first cluster contains
0 and 2, then 6 joins it. For single and complete linkage the last heights
are 8 and 14. Average and centroid methods on this ordered line give 34/3
for equal point weights and 10.5 for equal child weights. Ward heights are
the square root of twice the increase in within-cluster squared error.
For clusters of sizes a and b the increase equals the squared centroid
separation times ab/(a+b). Centroid and Ward distances are held internally
as squared floats. The 2e−5 tolerance for these values and 2e−6 for heights
allow float rounding at the scales 225 and 14 respectively.

**smilelinkage-001.** For UPGMC, WPGMC and Ward, a larger first cluster ID
causes overlapping update ranges. Merging IDs 2 and 0 shifts the squared
centroid distance to point 6 from 25 to 30.625 and the diagonal from zero
to 0.25. Visit each other ID once while keeping the result at the first.
The public merge methods specify no ID order. In automatic clustering
FastPair sorts the pair before merging, limiting exposure to direct calls.

A separate check permuted the five points 0, 2, 6, 14 and 26 in all 120
orders while combining ((0,2),6) and (14,26). The expected squared distances
are (20 − 8/3)², (20 − 3.5)² and 2.4 × (20 − 8/3)², respectively. At 3e−4
absolute tolerance for repeated float updates up to 722, the pin, parent
and union36a each missed 86, 84 and 86 results. The isolated and combined
corrections missed none. The 360 automatic hierarchies retained identical
merge arrays and heights across all five builds.

## Verification

JUnit Console passed 8/8 twice on 8b796f0e and 8/8 each on 2026.12.2,
4a80692d and union36a. The three corrected assertions failed only in
options, upper and reversed before correction. Isolated Java 8 patches
passed 3/3, 2/2 and 3/3. Combined verification with StreamingRanksTest,
RankStatisticsTest and FlexMatchTest passed 40/40. EuclideanPairsTest
also passed at processor counts 1, 2 and 4. Eight deliberately incorrect
controls failed. All three Java examples reproduced on the original pin,
parent and union36a and passed with isolated and combined corrections.
