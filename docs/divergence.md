# Probability divergence in bundled Smile

The JavaDoc on the four KL overloads explicitly describes asymmetry.
The Jensen–Shannon (JS) overloads specify the arithmetic mixture.
The implementation uses natural logarithms despite a description in
bits. Keep the existing natural-log scale throughout. The two callers
in `PartitionClustering` use dense JS. The sparse examples do not imply
a changed partition for these callers.

`DivergenceTest` uses nonnegative distributions, equal dimensions and
strictly ordered unique sparse entries. SparseArray.append omits zeros.
Invalid distributions and arbitrary index order are outside this panel.
Empty sparse inputs retain their exceptions.

## Direction and support

For **divergence-001**, a positive probability in P that is zero in Q
requires infinite KL(P‖Q). With P = (½,½) and Q = (1,0) the three
order-preserving paths return −½ ln 2 because they skip the second
coordinate. The mixed path with a sparse second input reverses the
direction and returns ln 2. Direction can also be isolated without zeros.
For Q = (¾,¼) the forward value is ½ ln(4/3) and the reverse is
¾ ln(3/2) − ¼ ln 2. With the correction the sparse second argument
keeps the forward order. A ratio using the smallest positive double
as denominator can overflow even though its logarithm, 1074 ln 2, is
finite. Evaluate the difference of logs in this case. Guard the dense
JS midpoint against rounding a positive mixture to zero at this limit.
This tests range behavior in floating point, without claiming exact
normalization below machine precision.

## Disjoint support

For **divergence-002**, disjoint unit masses both contribute ln 2 to
the average. The pin returns ½ ln 2 when either input is sparse, as
the iterator merge omits its tail or the mixed path skips dense-only
entries. The mixed correction reads the entire dense vector.

For each correction all 31 nonempty subsets of five bins are paired
in both orders. The 961 cases use uniform weights and four storage
combinations. For a subset P of Q, KL is the log of the ratio of
support sizes |Q|/|P|. Otherwise it is infinite. JS is independently
checked as H((P+Q)/2) − (H(P)+H(Q))/2 using entropy and StrictMath.log.
An absolute allowance of 2e-15 covers five weighted terms and subtraction
of the entropies. The large binary logarithm uses 1e-12 to allow rounding
of the multiplication by 1074. Infinity is required exactly.

The three unchanged builds failed the same four corrected methods.
The KL correction resolved three, the sparse JS correction resolved one
and the combined build passed all six methods. Both draft examples were
executed on all three originals, their own correction and the combination.
