# Percentile ranks and discrete histograms

[RankSummaryTest](../validation/java/src/test/java/RankSummaryTest.java) and
[DiscreteHistogramTest](../validation/java/src/test/java/DiscreteHistogramTest.java)
separate the conventions used by these classes. StatisticsOverview has its own
quartile implementation and is exercised here as a consumer of integer bins.

## Rank conventions

MedianStatisticFunctions documents ascending input and identifies the quarter,
half and three-quarter fractions. Its implementation averages adjacent values
at an integral interior rank and otherwise selects the one-based ceiling rank.
For fraction k/8 and size n the zero-based pair is floor((nk−1)/8) and
floor(nk/8). With values 2i²−12 the expected midpoint is the sum of the two
squared indices minus 12. All 112 ranks for sizes 1…16 were checked across
five representations. The selected even values give integral midpoints.

At a fractional midpoint the integer-list percentile returns a double, while
the long-list implementation explicitly truncates towards zero. These are
recorded conventions. The proposal preserves both. Integer summaries use
nearest rounding with half ties towards positive infinity. Integer and long
lists are sorted in place. The integer array and double collection callers
use copies. Percentages at the endpoints and empty integer samples have no
new policy here.

**median-001**. In CC.O the bond-distance matrix contains −1 between either
carbon and oxygen. The pinned median is 0 because adding half a unit before
casting shifts exact negative integers. A four-carbon chain controls ordinary
distances, including the positive half tie. The proposed change preserves
the disconnected sentinel. Mixed reachable and unreachable groups still use
the caller's complete distance list.

A length-two slice starting at index 1 of (0,10,20,100) gives 55 on the pin
because the offset is applied twice. The adjacent pair gives 15. A slice
starting at 2 throws on the pin. The same proposal handles overflow in
floating and integral midpoints and keeps whole long summaries above 2⁵³.
The public double return type still limits exact representation of large
long percentiles. PLS validation uses the ordinary double median and
PPNodeSimilarity uses the sorted double list at 0.75.

## Histogram conventions

Explicit bins include the lower bound and exclude the upper. The generators
include the requested maximum by extending the last bin, which also absorbs
any remainder. Tests enumerate all points and the two adjacent exterior
values for 13 lower bounds, 15 spans and eight requested counts. Additional
checks cover gaps, narrow ranges, all three insertion forms, large offsets,
and the counts returned by StatisticsOverview.evaluateIntegerBins.

**histogram-008**. The cumulative rank uses truncation at fractional counts.
One sample per bin over 100 bins yields exact integer ranks for every percent
from 1 to 100. The pin selects the preceding bin at 29, 57 and 58 for both
classes. The proposal multiplies before integer division. An in-tree caller
of the percentage method was not found. Existing fractional and zero-rank
behavior is preserved.

With a wide signed interval the difference can exceed the positive signed
range even when all boundaries fit. The pin throws NegativeArraySizeException
for four bins spanning ±2 billion or ±5 × 10¹⁸ in their respective types.
An exploratory ±8 × 10¹⁸ probe exhausted a bounded 256 MiB Java heap because
of the erroneous bin count. Only the negative-length cases are retained in
the suite. The proposal uses unsigned span arithmetic and accounts for the
minus sign when aligning columns. An exclusive upper endpoint beyond the
chosen integer type and totals above the public int range remain out of scope.

## Verification

JUnit Console passed 7/7 twice on 8b796f0e and 7/7 on each of 2026.12.2,
4a80692d and union29. Corrected expectations failed only the designated
method in each class on the pin, parent and union29. The isolated Java 8
corrections passed 4/4 and 3/3. Combined verification with SummaryStatisticsTest
passed 20/20. All seven deliberately wrong controls failed. Both Java examples
reproduced on the pin and parent and passed with isolated and combined fixes.

A separate check on the corrected combined build used Java Random(175) for
10,000 long pairs and requested 1…19 bins cyclically. BigInteger arithmetic
verified the truncated midpoint and every boundary, including 2,482 spans
above Long.MAX_VALUE. For both floating types, offsets 0…15, lengths 1…32
and seven eighth fractions gave 3,584 further slice queries per type.
