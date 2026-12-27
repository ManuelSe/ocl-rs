# Correlation under ranking and rescaling

`RankStatisticsTest` probes three independent defects in bundled Smile.
No claim about any particular chemistry predictor follows from these
public API calls. Each isolated build resolved only its own challenge.
The six tests passed together. Each example was run on the pin, release,
development revision, isolated change and combined proposals.

## Rank identities

* **smilecorr-001**. Completely reversed ranks give −1. At n = 2048
  the integer cube in n³ − n wraps to zero. The sum of squared rank
  differences is n(n² − 1)/3. Substituting −n for the denominator gives
  exactly 8388607 in place of −1 for all three overloads. Use a double
  before cubing. Test descending ranks with ties around the first
  overflow at 1291, then 4096 and 65536 observations. The small tie
  control uses independently centered midranks.
* **smilecorr-002**. Each pair of a strictly increasing triple must be
  concordant with the corresponding pair of another increasing triple.
  Integer minimum minus maximum wraps to +1. Minimum minus zero is still
  negative. The pin therefore has two concordant pairs, one discordant,
  giving +⅓. Products of two differences as small as 2⁻⁷⁰⁰ also round to
  zero despite both orders being strict. Use signs, widened subtraction
  and long pair counters. A comparison-based oracle checks all 125 triples
  from five integer boundary values. The finite panel does not assign a
  missing-value policy to NaNs.

## Changes of units

For **smilecorr-003**, the sample variance of (−u,0,u) is u². At both
u = 2⁴⁰⁰ and u = 2⁻⁴⁰⁰ this is representable but the variance product
overflows or underflows. The matrix routine takes separate roots. Check
the vector correction on 101² pairs of powers of two by varying each
exponent from −500 through 500 in steps of 10. Negating one vector must
give −1 at every pair. Ordinary scales, exact sample covariances, a
constant vector, incompatible lengths and too-short samples are controls.
The calculation assumes finite individual variances and covariance.

Allow 2e-15 absolute error on normalized values to accommodate rounding
of square roots, ratios and tie adjustments. For example, the corrected
Kendall result for the increasing integer triple is 1.0000000000000002.
The tests do not clip it.
