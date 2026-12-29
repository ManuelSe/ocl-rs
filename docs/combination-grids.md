# Combinations, descriptor pairs and nearest neighbours

These checks exercise public Java methods on 8b796f0e. Both proposed
corrections are pending review.

## Combinations in chemistry

[ChemicalCombinationsTest](../validation/java/src/test/java/ChemicalCombinationsTest.java)
compares all 55 positive subset sizes through ten objects with an independent
powerset filtered by population count. Indices must increase within each
subset and rows are lexicographic. A request for more objects than available
returns null. Pascal addition verifies all binomial coefficients through row
96. The exact value of 21! exceeds signed 64-bit range.

The [subpharmacophore](subflexophores.md) generator selects unordered
subsets. The [metal coordination](metal-coordination.md) scorer also
permutes a subset after fixing the first ligand at site zero. For four,
five and six sites the expected assignments are the tuples with no
repeated site. All 12 occupancy cases from two ligands through full
occupancy are checked. The permutation operation changes its input and
returns separate snapshots. The fixed-first convention is a property
of this enumeration. Geometric equivalence of all possible first
positions is a separate question.

For each of 64 three-axis grids, explicit nested loops supply all rows
in order. Both integer overloads and the generic Cartesian product
agree for positive sizes. Duplicate labels retain their multiplicity.
The count overload rejects a product beyond the signed integer limit.
Zero-length subsets, malformed axes and oversized materializations
are outside this pass.

Two alkyl synthons and three terminal groups yield six distinct products.
The hit retains the two synthon sets. Actual assembly through
`SynthonReactor.react` removes the matching connectors. Carbon counts,
the terminal N, O or F and the bond count are checked directly.
The list utility checks include order, record separators and integer indices.

## Fingerprint and row controls

[DescriptorGridTest](../validation/java/src/test/java/DescriptorGridTest.java)
checks the complete four-by-four grid for CCO, CCN, OCC and benzene.
Jaccard similarities are counted from bit membership, rounded to float
and transformed with exponents 0.85 for PathFp and 0.6 for SphereFp.
Reversing ethanol leaves both descriptors unchanged.

CCN and CCO give different sphere descriptors but identical path words.
For the three pairs of differing path labels, Java's string seed and
first bounded random draw produce the same 512-bit positions. N and O
both select 370, C-N and C-O select 316, and C-C-N and C-C-O select 272.
The common paths C and C-C select 371 and 318. The test independently
packs these labels into all eight words. These identical bits are a fingerprint collision and
do not imply molecular identity.

Identifier tests preserve records across a shuffle without depending on
the order. Equal keys in a map retain the last value. Long IDs work on
the object itself. Returned score coordinates are integer-valued because
`ScorePoint` extends `Point`. The pair checks use representable IDs.
Text records are read from a local fixture and ordered by score and axes.

## Similarity workers (similaritymc-001)

[SimilarityPairsTest](../validation/java/src/test/java/SimilarityPairsTest.java)
uses two unit axes and the direction (3,4). Cosines are 0, 0.6, 0.8 and 1.
The queue and matrix floor zero to 0.01. A two-list call produces every
ordered pair even when the lists are identical. A one-list call computes
each unordered pair and each self-comparison, then mirrors the matrix.
Queue order is unrestricted. Running again clears undrained results.

The planned counts are 0, 1 and 3 for one, two and three entries while
the observed results and successful evaluations number 1, 3 and 6.
The class history explicitly records inclusion of identical labels.
The correction counts the diagonal and leaves all scores untouched.

With one visible processor the default worker count becomes zero.
Both a direct two-list run and a KNN model fit then throw an illegal
argument exception. A bounded child JVM checks this case. The correction
ensures at least one default worker. Explicit worker counts remain unchanged.

## Neighbour selection (knn-001)

[KnnOrderTest](../validation/java/src/test/java/KnnOrderTest.java) trains
on (3,4), (4,3), (1,0) with responses 0, 1, 10. For query (1,0) and two
neighbours, the last two rows have the largest cosines. Their weighted
prediction is (0.8 + 10) / 1.8, about 6. Float scores and double sums are
checked exactly. All six matrix predictions agree. Three scalar results
differ because a higher score overwrites a retained neighbour.
With orthogonal and opposite features, the matrix floor gives equal
weights and a prediction of 5. The scalar method returns 2.

The proposal shares the matrix replacement rule with single-row calls
and mirrors the 0.01 floor locally. That constant must stay aligned with
the worker. No public method was added. Controls include a single
neighbour, two response columns and 48 concurrent scalar predictions.
If only one CPU is visible the ranking checks use a bounded two-CPU JVM
to isolate the startup issue described above.

## Verification

The four classes passed 11/11 on the pin with two and one visible CPUs,
on 2026.12.2, on 4a80692d and on the previous combined build. Temporary
wrong expectations failed all 11. The adjacent SubFlexophoreTest,
MetalCoordinationTest and SynthonAssemblyTest passed 34/34 on the pin.
The new tests map 69 previously unmapped public signatures. Diagnostic
examples, main methods and static utility constructors are excluded.

On the pin, parent and prior combination only `workerCountAndDiagonal`
and `trainingOrder` failed with corrected expectations. Both isolated
patches passed their focused classes, and all 11 tests passed with both
changes on the parent and prior combination. Java 8 examples reproduced
the original and corrected outputs in isolation and in combination.

The optional [KnnSweep](../validation/regression/KnnSweep.java) checks
every permutation of five rows at k from one to five. A direct weighted
sum in descending cosine order has absolute tolerance 1e-13 for different
summation orders of up to five double terms. Scalar and batch equality
is checked exactly. On 4a80692d, 395 of 600 predictions differed before
the change and none afterwards. All batch and training outputs matched
byte for byte. Run with the respective JAR paths in the environment.

```sh
java -XX:ActiveProcessorCount=2 -cp "$PARENT" validation/regression/KnnSweep.java 395 >before.txt
java -XX:ActiveProcessorCount=2 -cp "$PATCHED" validation/regression/KnnSweep.java 0 >after.txt
cmp before.txt after.txt
```
