# Flexophore distance bins

[DistanceBinsTest](../validation/java/src/test/java/DistanceBinsTest.java)
checks [DistHistHelper](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/descriptor/flexophore/DistHistHelper.java),
MolDistHistHelper, MultCoordFragIndex, ConstantsFlexophoreGenerator and
DescriptorWeightsHelper. Run `python3 scripts/project.py test-java` for
the unchanged pin. All proposals remain subject to scientific review.

## Measurement controls

Distances are in ångströms. The 80 bins have width 0.5. The terminal
value 40 is included. Samples just below, on and just above each
boundary check both point orders and the overrange error. Exact
distances of 5 and 2 from paired coordinate sets give equal mass in
bins 10 and 4. A clone must own its coordinates and atom indices.
Unequal conformation counts must fail. Separate checks preserve
per-atom category digits, leading zeros, nulls and parse errors.

## Provisional discrepancies

- **disthist-001**. With frequencies 49, 1 and 49 at indices 2, 4
  and 10 the 50th observation belongs to bin 4. The pin reports 2
  for the lower median and 6 for the midpoint of the two scans.
  The correction rounds the cumulative threshold upward on odd totals.
  Expand all 125 three-bin samples of odd size up to nine for direct
  indexing. Also check 50 balanced odd inputs and 50 even ties.
  Even ties keep the lower bin in getMedianBin and the rounded
  midpoint in getRangeStatistics. Pair selection may change.
- **disthist-002**. The double overload uses an integer accumulator.
  Weights 0.25 and 0.75 yield two negative bytes. Integral counts in
  a 1 to 3 ratio also fail when the total exceeds the signed integer
  limit. The proposed double accumulator preserves the ratio at all
  four tested binary scales. Rounding remains per bin. Three equal
  inputs still give 33 each. Normal generator inputs are integral counts.
  Negative weights and floating-point overflow are outside this check.
- **disthist-003**. For two nodes the only pair must win, including
  one whose entire mass is in bin zero. Both selectors currently pass
  negative indices to SubFlexophoreGenerator.getSubFragment. Initializing
  below the first bin preserves strict tie order. The test checks both
  selectors with a carbon and oxygen node, all 80 individual bins and
  an even split between bins zero and three. Empty histograms, missing
  eligible pairs and range summaries with no pairs remain open.

Both expectation sets ran on 8b796f0e, fca222ea, 4a80692d, the three
isolated fixes and the cumulative build. Each of 14 runs of nine tests
matched the exact named outcome set. The zero-bin control checks the
specific exception class. All three Java examples ran on those parents,
the corresponding isolated fixes and the cumulative snapshot.
