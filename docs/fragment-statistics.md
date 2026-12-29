# Bond fragment statistics and sampling

[FragmentStatisticsTest](../validation/java/src/test/java/FragmentStatisticsTest.java)
covers the estimator and sample records.
[FragmentObjectiveTest](../validation/java/src/test/java/FragmentObjectiveTest.java)
covers the conversion workers, coverage ordering, row interchange and complexity
score. These tests supplement the [exhaustive generators](fragment-generators.md)
and [fragment peak checks](fragment-peaks.md). The pin is 8b796f0e.

## Independent bond sets

For small molecules every nonempty subset of the indexed bonds is considered.
Starting from one endpoint, only selected edges touching the reached atoms
are removed. A subset is connected exactly when all its edges can be removed.
The oracle uses endpoint pairs, without neighbour arrays, growth rules or
IDCodes. Both the index list and the corresponding bits are checked. Order
is irrelevant and duplicate masks are rejected. Occurrences remain distinct
when their chemical structures are equivalent.

At a limit one below the bond count, every row from one through the limit
agrees on a path, branched path, cycle, disconnected pair of paths and fused
rings. One estimator is reused. Reading before generation raises an error
after each reset. The index storage spans eight 32-bit words and 257 bonds
are rejected. D and T remain indexed. Sample records are ordered by fragment
size, including ties, and updating an estimate leaves the exact count intact.

### Proposed correction fragmentestimate-001

The following observations are retained with `PIN = true`. Independent
expectations are checked on the proposed revision. Review is pending.

| Input | Original observation | Expected |
| --- | --- | --- |
| Hexane, limit 2 | 3 starts and 3 adjacent pairs | 5 starts and 4 adjacent pairs |
| Cyclohexane, limit 6 | 7 singletons including index 6 and 7 full-size sets | 6 singletons and one complete ring |
| Butane plus ordinary H on carbon 0, limit 2 | Extra pair of bonds 0 and 3 | Only the two adjacent pairs on the carbon chain |
| 33 carbons in a path plus ordinary H on carbon 0, limit 2 | Array bounds exception | 32 starts and 31 adjacent pairs |
| 18 bonds in a path, limit 17 | Sample end 10000 exceeds the list size | Three 16-bond paths and two 17-bond paths |

The original seed count is the requested limit plus one. Changing it to
`getBonds()` keeps every start in range. The two expansions use
`getConnAtoms()` to stay in that same domain. Neighbour, ring and CIP
helpers all reproduce the ordinary-H result. The sampling threshold is
16 parent bonds. On the 18-bond path the initial seed count is already
correct. The sample must fit the population, so all three parents are
used. For each length k from 1 to 17 the expected masks are every shift
of k consecutive set bits within the 18 positions.

No production caller of `UniqueFragmentEstimator` was found on the pin.
The public getter's comment says atoms although the storage, growth and
arguments use bonds. Tests concern sizes through the requested limit only.
The additional internal growth row is left intact. Correct enumeration
may consume more memory. Random samples above 10,000 parents, capacity
exhaustion and the lifetime of pooled records after reuse are unverified.

## Workers and objective

Two independent `RunBondVector2IdCode` workers share a closed input pipeline
and an output pipeline. The CCOCC windows have two distinct structures
at each of sizes one and two. Grouping strings up to reversal supplies the
identity oracle. Every returned mask must occur once, with equal structures
sharing an IDCode and distinct ones differing. A drained empty batch and
a repeated batch check worker reset. Futures and shutdown are bounded.

The regular statistics test checks the no-bond input and capacity accessors.
Positive infinity in the empty row is a pin observation from division by
zero. The uninitialised collection is null. The coverage comparator orders
by the number of selected bonds, with ties across different positions.

For each eight-bond chain, window counts up to reversal are serialized
and recovered as XML. Eighths have exact binary and four-place decimal
representations. Rows are sorted by bond count. The regression uses sizes
one through three, including when a fourth row is supplied. The fitted slope
is half the natural log of the ratio of the endpoint counts. For CCCCOCCCC
the ratio is 3/2 and reflection leaves five distinct sites among nine atoms.
For FCCCNCCOC the ratio is 5/4 and all sites differ. Scores multiply slope
by 5/9 and 1 respectively. An absolute allowance of 1e-14 covers double
rounding in logarithms, regression and scaling. Counts and masks are exact.
The factor getter retains its original sentinel of −1 after scoring.

## Reproducible checks

After the Java pin has been built, the large allocations can be exercised
separately in [FragmentWorkers](../validation/regression/FragmentWorkers.java).

```sh
for mode in defaults statistics parallel
do
  timeout 75s java -ea -Xmx1800m -XX:ActiveProcessorCount=2 \
    -cp .cache/source/target/openchemlib-2026.12.1.jar \
    validation/regression/FragmentWorkers.java "$mode"
done
```

The large defaults create pools of a million and ten million objects.
The first nonempty insertion in the statistics engine allocates a table
sized for 200 million entries. Processor count is bounded because the
parallel generator allocates a pool per worker and polls termination
at ten-second intervals. It runs with one extraction worker here.
Concurrent extraction updates are unverified. These three entry points
remain outside the ordinary JUnit call inventory.

All three modes passed on the pin, 4a80692d and the prior combined build.
Two statistics workers returned nine expected rows with collected IDCodes
on COCCC, CCCCC and CCCOC. The chain counts were 2/3/2, 1/1/1 and 2/3/2.
The parallel run counted seven single bonds and five pairs across butane
and pentane, each structure occurring in two molecules. Cyclopropane
contributed none with ring cleavage disabled.

The two test classes passed six JUnit checks on the pin, 2026.12.2,
4a80692d and the prior combined build. Two pin runs alongside
`FragmentBitArrayTest` and `FragmentGeneratorTest` passed 22/22 each.
Temporary wrong expectations failed all six new checks. With corrected
expectations only `seedAndSampleBounds` failed on the pin, parent and prior
combined build, with all five subcases detected. All six new
tests passed on the isolated and combined corrections. The Java 8
example printed `3 3` on those three unchanged builds and `5 4` on both
corrected builds. The two JUnit classes add 44 previously unmapped public
calls across the search and models inventories.
