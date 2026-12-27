# DoubleVec

[DoubleVecTest](../validation/java/src/test/java/DoubleVecTest.java)
exercises the 53 declared public constructors and methods of
[DoubleVec](../upstream/openchemlib/src/main/java/com/actelion/research/util/DoubleVec.java)
in OpenChemLib 2026.12.1. The compiler also emits a bridge for
`Comparable`. [Matrix](../upstream/openchemlib/src/main/java/com/actelion/research/calc/Matrix.java#L2815-L2835)
uses vector ordering to sort rows,
[MatrixFunctions](../upstream/openchemlib/src/main/java/com/actelion/research/calc/MatrixFunctions.java#L357)
uses the array Tanimoto overload and
[VectorSimilarity](../upstream/openchemlib/src/main/java/com/actelion/research/calc/VectorSimilarity.java#L65-L69)
normalizes inputs before taking their cosine. No use of the cached
inverse metric or fast distance was found in these callers.

## Independent expectations

Enumerate all 256 ordered pairs of subsets of a four-element universe.
Binary entries give an exact set oracle. Intersection size gives the
dot product, symmetric difference size gives squared Euclidean distance
and intersection over union gives Tanimoto similarity. Overlap uses the
smaller set size as its denominator. Preserve IEEE NaN on division of
zero by zero. The first entry is the least significant bit, so reversing
the four bits gives lexicographic rank.

For [3, 4] and [−1, 2] the dot product is 5, squared lengths are 25 and
5 and similarity is 5 / (25 + 5 − 5). Doubling both vectors preserves
it. The difference [4, 2] gives squared distance 20 and sum of absolute
cubes 72. Preserve the observed square root of the L1 sum for
`getManhattanBlockDistance`. Its intended convention is undocumented.
Check unit vectors, cancellation order, overflow, underflow, signed
zero, infinities and NaNs without numerical tolerances.

Array constructors, clone and replacement setters copy entries.
`get()` and `toArray()` expose the backing array. Reduction preserves
the requested order and duplicates. Check invalid indices, negative
sizes, null input, unknown metrics and incompatible addition. The
misspelling `devide` is part of the Java API. Formatting follows locale
symbols and includes trailing spaces. Unseeded perturbations are checked
by bounds, zero ranges and endpoint probabilities. No random sample is
used as an accepted observation.

## doublevec-001 · fast squared distance

For entries 1 through n against zeros the independent sum of squares
is n(n + 1)(2n + 1)/6. Both entry points return that sum at all lengths
0 through 33. For every incomplete block of four a caught exception
is printed. The test temporarily redirects stderr under JUnit isolation
and restores it in a finally block. With [3, 4] against [0] the pinned
method reports 9 after catching the missing second entry.

The proposed loop processes complete blocks and adds the tail in order.
A short second operand now propagates the declared bounds exception.
The existing treatment of surplus entries in a longer second vector
is unchanged.

## doublevec-002 · cached inverse Tanimoto distance

Construct [2] and [1] with precomputation enabled. Change the first
to [1]. Both inputs are now identical and nonzero. The direct distance
is zero, while the cached route gives 1 − 1/(4 + 1 − 1) = 0.75.
Writing [3] through the same exposed array gives −0.5 instead of
1 − 3/7. Without precomputation the pinned inverse route returns NaN
even for identical [1] inputs.

The proposal discards cached self-products before mutation or array
exposure and recomputes any missing terms when needed. Products of
unchanged, unexposed inputs remain reusable. After array exposure
repeated calls can cost additional work because writes through a retained
reference cannot be detected. Check each mutator and both array aliases.
The all-zero pair still yields NaN.

## doublevec-003 · ordering and typed equality

[2] compares equal to [2, 0], yet reversing the comparison throws.
Both typed equality methods have the same asymmetry. With equal lengths
[NaN] ties with [1] and [2], which compare differently against [2].
That violates the substitution requirement for ties in Comparable.

Check the proposed ordering on all 121 pairs in an explicit sequence
including empty vectors, proper prefixes, infinities and NaN prefixes.
Shorter prefixes come first and NaNs follow numbers. Signed zeros remain
tied. Typed equality retains the primitive NaN rule and rejects unequal
lengths. Object equality remains identity based.

## Verification

Run `python3 scripts/project.py test-java` after suite integration.
Eight targeted Maven tests passed with no skips. Standalone JaCoCo on
the pin reached 292/292 lines, 126/126 branches and 56/56 instrumented
methods. The observation checks passed twice on the pin and once each
on 2026.12.2 and 4a80692d. Setting PIN to false exposed exactly the
three failures on every unchanged build. Each isolated proposal
removed its failure. The combined changes passed all eight tests on
the pin and snapshot. Each Java example was compiled for Java 8 and
checked on all three original builds and its isolated and combined
changes.
