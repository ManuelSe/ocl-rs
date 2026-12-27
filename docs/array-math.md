# Array operations in bundled Smile

`ArrayMathTest` records two behaviors in the public math utilities.
No production calls to these specific overloads were found in this
source tree. The proofs concern their API results.

* **smilearray-001**. Concatenating two arrays of lengths one and two
  must return exactly three elements. Four are allocated because the
  outer length is added twice. Five actual elements then exceed that
  allocation. Sum the inner lengths instead. On corrected builds use
  all 125 triples of lengths zero through four, fill consecutive values
  and require them in order through both c and cbind. Cover int, float,
  double and String. Square rows, null strings, aliases in rbind and
  a single primitive array retain their original behavior. A result
  larger than the maximum Java array length remains outside the tests.
* **smilearray-002**. For the two integer endpoints and zero the middle
  absolute deviation from zero is 2147483647. Integer absolute value
  cannot represent the magnitude of the negative endpoint, giving
  a median of zero. Opposite float endpoints also exceed float range.
  Use double storage when necessary. The first median can still reorder
  the input. On the wide path the original array no longer receives
  the residuals. Require the normal in-place residual multiset for all
  three primitive types. The corrected branch sorts long differences
  independently for all 2,401 ordered samples of size four from seven
  values near zero and the integer limits.

All three unchanged builds reproduced both corrected failures, each
isolated change resolved only its own and the combined build passed all
four methods. Examples were compiled and run separately.

`ArrayContractsTest` uses the QuickSelect rank convention (indices
floor(n/4), floor(n/2) and floor(3n/4)), without interpolation. It
compares against sorting a fresh copy for every one of 1,092 sequences
of lengths one through six over −1, zero and one. The tests include
first-index tie handling, 511 boolean vectors including the empty case,
slicing with repeated and invalid indices, rectangular reductions,
transpose independence, and 25 half-grid points in both orientations
of a concave polygon. Boundary conventions are outside that geometry test.
