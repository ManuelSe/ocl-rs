# Descriptor clustering

[DescriptorClusterTest](../validation/java/src/test/java/DescriptorClusterTest.java)
uses public Clusterer with the 512-bit long fingerprint handler at pin
8b796f0e. These are constructed bit sets. A population of molecules
with disjoint fingerprints is not assumed.

## clusterer-001

Set one different bit in each of three otherwise empty fingerprints.
All pairwise intersections are empty and all unions are nonempty.
The Tanimoto similarity is exactly zero. The documented count-only
call with threshold zero and target two must choose one of the three
ties. The reference instead leaves both indices unset and throws.
With a positive threshold of 0.25 all three clusters should remain.

On a single processor the positive-threshold case finishes selection
and then attempts to shut down a null executor. With two processors
the call succeeds. Immediate cancellation leaves the pool open on
the pin. A bounded child JVM checks shutdown status by reflection
and closes any remaining pool. The serial and parallel count tests
are also isolated so an exception cannot strand a worker in JUnit.

The proposed change allows zero to beat the initial maximum, guards
the missing-pair case and closes a per-call executor on every exit.
A tie is checked by cluster count and number of representatives.
The identity of the chosen pair remains unspecified. Interrupted
waits and exceptions from a custom worker remain outside this fix.

## Weighted linkage

Use bit sets encoded by 1, 3, 7 and 8 in the low word. The 3 and 7
sets merge first with similarity 2/3. The similarity of this cluster
to 1 is the mean of 1/2 and 1/3, or 5/12. Compare thresholds 0.41
and 0.42 under three input orders. The 8 set remains alone. At 0.41
the representative of the triple must be 3 because it has the largest
sum of pairwise similarities. Renumbering must yield contiguous labels.
Check the within-cluster similarities after the representative pass.
Cross-cluster entries can still contain linkage values. The public
accessor does not specify that they are original similarities.
