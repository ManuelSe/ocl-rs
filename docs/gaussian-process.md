# Gaussian process regression and cluster state

These Java observations cover the bundled Smile classes and the OCL Gaussian
process wrapper. The tests use synthetic numerical data with no molecular
units. The three proposed corrections remain pending review. Tests with
`PIN = true` keep the observed failures distinct from corrected expectations.

## Analytical controls

* [ProcessFitTest](../validation/java/src/test/java/ProcessFitTest.java)
  exercises both trainer overloads, the direct inducing-point constructor,
  coefficients, shrinkage, prediction, serialization and OCL model reuse.
  For inputs (−s, 0, s) and width s, the response (−1, 0, 1) is a Gram
  eigenvector of eigenvalue 1 − exp(−2). The coefficients equal the response
  divided by that eigenvalue plus the shrinkage. With reversed outer knots,
  the middle row cancels by symmetry in (GᵀG + λKtt)w = Gᵀy. The two retained
  weights swap order. A linear kernel with one knot instead gives 8/(8 + 4λ).
  Three distinct points with three centers determine OCL's width as
  (1 + 2 + 1)/6. Both row orders give the same held-out predictions.
  Absolute tolerance 5e−14 covers floating-point evaluation and solves of
  order at most three with moderate conditioning and order-one outputs.
* [ClusterScoreTest](../validation/java/src/test/java/ClusterScoreTest.java)
  covers the BBD and Lloyd implementations, single and multiple fits, cluster
  accessors and prediction, each seed metric and generic medoid selection.
  Repeated orthogonal points give a unique zero-loss partition up to label
  permutation. Exact distance ties retain the first center. Dedicated threads
  isolate the seeded Smile random streams.
* [CentroidTreeTest](../validation/java/src/test/java/CentroidTreeTest.java)
  checks tree assignment with and without output labels. Direct squared errors
  of 0, 2, 5, 0 and 2 sum to 9, with component sums (−4, 4) and (6, 0).
  The two adjacent-value fixtures exceed the existing leaf tolerance.

## Findings and limits

* **smilekmeans-001**. Lloyd fitting explicitly permits missing coordinates.
  A shared first coordinate distinguishes centers 0 and 10 even when the
  second is missing. Prediction returns cluster zero twice. Independently,
  the one-step fit of (0, 1, 2, 5, 6, 7, 20) assigns the first four to 2
  and the others to 11. The assigned squared loss is 136. Both variants
  report 146.75 from before the center update. The proposal keeps the
  assignments and scores them at the limit. Retraining may select a different
  run. Stored scores are unchanged. A saved model can predict differently on
  partial rows. The OCL wrapper uses a single run and reads centers directly.
  No new policy was chosen for rows with no shared coordinates.
* **smilebbd-001**. Starting at 2²² or 2²⁶, an adjacent pair has its midpoint
  rounded down. The lower partition is empty and construction exhausts the
  stack. Shifting the pair one representable step up rounds the midpoint up,
  allowing pruning of one exact match. Adjusting the cutoff and bounding
  radius preserves the leaf threshold. Aggregate overflow remains out of scope.
* **smilekernel-001**. At one width of separation, r = exp(−0.5) and responses
  (1, −1) with shrinkage 0.5 give weights ±1/(1.5 − r). Widths 1e±200 give
  NaN through overflow and underflow before exponentiation. Saving the width
  permits scaled differences. A lost width in an old stream cannot be
  reconstructed. Previously invalid fits need retraining. These extreme
  scales and adjacent coordinates are unusual numerical probes. Neither
  establishes prevalence in routine chemistry.

## Verification

JUnit Console passed 8/8 twice on 8b796f0e and 8/8 on each of 2026.12.2,
4a80692d and union31. The corrected assertions failed in exactly one method
per class on the pin, parent and union31. Java 8 isolated patches passed 4/4,
2/2 and 2/2. Combined checks with PositiveFactorTest passed 10/10. All eight
deliberately wrong controls failed. Three Java examples reproduced on the pin,
parent and union31 and passed with isolated and combined patches.

For a sensitivity check, Java Random(18) supplied 100 successive row-major
20 × 2 samples of nextDouble() × 100. With one Smile thread, seed 1 through
100 by sample, three centers, both algorithms and one iteration, the reported
loss differed from the assignment by more than 1e−7 on 68 single fits and
47 best-of-three fits per algorithm. No differences exceeded this bound after
correction. Single-run assignments and centers stayed identical. Of 100
best-of-three results, 21 changed per algorithm. With 100 iterations there
were no score, center or label changes. An ordinary model trained on
(−0.7, −0.1, 1.2) with y = (1, 0, −1), width 1.2 and λ = 0.1 retained exact
predictions at i/100 for i from −500 to 500 after serialization in each
direction between the pin and the combined build.
