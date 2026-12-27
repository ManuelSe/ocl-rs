# Array statistics and membership

[ArrayCalculationsTest](../validation/java/src/test/java/ArrayCalculationsTest.java)
checks [ArrayUtilsCalc](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/calc/ArrayUtilsCalc.java).
Run `python3 scripts/project.py test-java` for fixed-pin behavior. This
class is distinct from com.actelion.research.util.ArrayUtils.

## Statistical checks

- **arraycalc-001**. For all 255 nonzero vectors with four entries
  between 0 and 3, sort a copy and integrate the empirical Lorenz
  curve by trapezoids. Repeat after multiplying by eight. The pin
  overwrites the running difference instead of summing it. Its final
  pair is the last observation with itself. The population coefficient
  for (0,0,0,4) is 0.75. The two independent divisions can differ by a
  final rounding step, bounded here by 2e−16. A zero total still gives
  NaN. Numerical overflow for extreme weights is outside the panel.
- **arraycalc-002**. An integer midpoint must reproduce an equal pair,
  including negative integers and both range limits. Widen before adding,
  preserving the positive half-tie convention across both signs.
- **arraycalc-003**. Two finite doubles can overflow during addition even
  though their midpoint is representable. Halve first only on overflow.
  Verify tiny subnormals, opposite signs and ordinary samples.

The quartile checks retain the in-place sort. Pearson controls use
standardized inputs for the standardized helper. The ordinary overloads
accept raw data, including point and matrix forms. Sample variances use
n−1. No behavior for percentiles at fractions zero or one is inferred.

## Membership checks

- **arraycalc-004**. Comparing arrays of different lengths must not
  terminate the search for earlier duplicates. Retain the first object.
- **arraycalc-005**. Order-independent equality must be symmetric.
  Compare 81 ordered pairs of lists including empty, repeated and
  permuted entries. The proposal counts multiplicities. The atom-match
  caller uses fixed-width lists of distinct indices. The separate
  [marked-query proposal](extended-graph-functions.md) avoids losing
  information about the position of the marked atom.
- **arraycalc-006**. A repeated element of the second array is not an
  overlap when it is absent from the first. Preserve traversal order
  and repeated genuine hits. No caller policy of deduplicating both
  inputs is assumed.

Other tests exercise signed-byte and integer filters at the ends of a
window, sum overloads, primitive and object copying, reversal, resize
padding and set membership.

All 20 runs of fourteen tests matched their exact outcomes across
both expectation sets on the pin, release, snapshot, six isolated
proposals and cumulative build. Each proposal changed only one named
result in this panel. The six examples also reproduced independently.
