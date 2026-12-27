# Binary Skeleton Spheres

[BinarySkeletonTest](../validation/java/src/test/java/BinarySkeletonTest.java)
checks the `BinSkelSpheres` handler, version 10052017. Each of the 512
positions uses the sum of a pair of adjacent counts, each between 0 and
63. For the first eight occurrences one additional bit is set per count.
Further bits are added at 9, 10, 12, 16, 24, 40 and 72. Positions wrap
modulo 512. Overlaps count once. Bit zero is at the low end of the last
word. A BigInteger reference using this threshold list checks all 4,096
pairs and all 512 starting positions across the panel. The chemistry cases
check permutations, aromatic representation, charge, stereo and encoding.
The count generator used in these comparisons is itself an OCL dependency.

Similarity uses the intersection over union of set bits followed by
`correctionTS`. Signed word boundaries, disjoint and identical sets and
a half intersection exercise the correction. Its monotonicity is checked
on a 512-step grid. The separate legacy `standardize` utility can return
negative values. No use on the score path or promise of normalization
for that utility was found.

## Failure marker

For descriptor-005, a failed calculation is passed through the inherited
encoder and both decoders. The marker becomes an empty array. Comparing
it with ethanol gives NaN or an array bounds exception depending on order.
Null gives a null pointer exception. The proposal checks both inputs with
`calculationFailed` before the loop, following AbstractDescriptorHandlerFP's
zero score for failed inputs. An empty molecule produces 16 zero words.
Comparing two such fingerprints remains undefined (NaN). No changes to
the score function, descriptor layout or version are proposed.

All eight characterizations passed on the pin, release and snapshot.
The proposed correction changed only the failure test on the isolated and
combined builds. Both passed all eight corrected tests. A separate replay
compared 100,000 pairs of 16-word vectors on the snapshot, isolated fix
and combined build. Starting with Java Random seed 7081, draw the first
word of each pair with nextInt, then use the same word, a second draw or
the complement according to the zero-based vector index modulo three.
Repeat per word. Both argument orders agreed, with identical serialized
float scores across builds. This leaves arbitrary malformed lengths
outside the test contract.
