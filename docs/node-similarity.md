# Flexophore interaction node similarity

[NodeSimilarityTest](../validation/java/src/test/java/NodeSimilarityTest.java)
covers all five PPNodeSimilarity modes directly and through
DescriptorHandlerFlexophore.getObjectiveCompleteGraph, including the
handler's thread-safe copy. Run `python3 scripts/project.py test-java`
after registration. Build nodes with add followed by realize as in the
[point tests](point-node.md).

## Independent score checks

The test derives pair scores from fitted potentials without asking the
interaction similarity table for its distances. The fit is an input
to this comparison. Its construction is outside this test. Following
the [profile audit](interaction-profiles.md), search each potential
on a 0.05 Å integer grid from 1.6 to 4.5 Å. Stop when the energy has
risen more than 0.5 above a negative minimum. A missing potential
has zero observations and the reference well (4.5, 0). For each
probe, weight the following quantity by the two observation counts
added together. Subtract the weighted mean from one.

```text
|difference in well locations| / 5.8 + min(2, |difference in depths|) / 4
```

For saturated C, N and O, add the hybridization flag 3 shifted left
seven bits to the atomic number. Call the resulting C–O and N–O
similarities c and n. Here c < 0.89 and 0.91 < n < 0.94. Comparing
{C,N} with {O} in either order gives these expectations.

| Mode | Score | Reason |
|---|---:|---|
| Simple | c × n | One match per type on the larger side |
| Hard product | n | Both nodes have heteroatoms, so carbon is filtered first |
| Hard average | 0 | The C–O match fails the default 0.89 cutoff |
| Optimistic | n | The upper quartile of two scores is the larger one |
| Carbon | n | At 50% carbon, carbon is excluded |

For equal counts the hard list chooses the valid orientation. In
{C,N} against {F,O}, neither match for C reaches 0.89. Both F and O
can match N. Reverse the arguments and require the same two scores.
For four sorted scores the 75th percentile averages the top two.
Additional controls exercise the 60% carbon boundary using repeated
types, an exact 1.0 identity threshold, both empty nodes and a single
empty node. The optimistic percentile does not apply the final hard
rejection of product and average modes. Pair comparisons use 1e−11
absolute tolerance for the profile sums and products.

## ppnode-009 · S2-B combined proposal

### Serial factory · S2-A

The public getInstance documentation recommends this entry point as
the serial constructor. With simple mode requested first, carbon mode
returns c ≈ 0.844856 for C against O. Reversing the order gives zero
for simple mode. The constructor and direct methods produce distinct
expected scores. Both orders run in fresh class loaders to avoid
modifying other tests' caches. The current factory uses one process-wide
instance per defining class loader. No thread-local mode selection or
in-tree factory caller was found. Descriptor objectives each construct
their own scorer, including those of getThreadSafeCopy.

The proposal caches each of the five supported modes separately.
The threshold, verbosity and matrix are still shared within a serial
mode. Lookup is synchronized. Scoring on a shared object is still
unsuitable for concurrent use. Unsupported mode values get fresh
scorers. The constructor ignores the legacy table version argument,
so no version selection is introduced.

### Matrix capacity · S1-B

The 77 noncarbon keys among the 80 resource keys pass isValidType.
A manually built node with 20 such types matches itself perfectly.
At 21, an array index exception is thrown when filling the scratch
matrix. The list path logs the offending pair and wraps the exception.
This also reproduces with the default descriptor objective. A self-match
should have a unit diagonal and hence score one. No 20-type restriction
was found on PPNode.add or the similarity API. The intended practical
size limit remains less certain. No 21-type node generated from a
typical molecule has been established here.

A square scratch matrix is grown on demand and retained at the largest
requested size. The existing 20 × 20 initial allocation and all selection
rules are preserved. The corrected tests cover 20, 21 and 77 types
followed by one type, with square and rectangular comparisons.

## Verification

The four JUnit tests passed with assertions enabled twice on 8b796f0e
and once on each of 2026.12.2, 4a80692d and combined e2f268c4. A
separately compiled PIN=false copy failed only reuseByModeAndSize on
each unchanged build and passed 4/4 on each with the proposed class.
The draft example was compiled with javac --release 8 and replayed
before and after on all four. On 4a80692d each correction was also
compiled separately. The mode correction left the index failure and
the capacity correction left the wrong C–O score. With both changes
87 existing pin tests passed under this filter.

```text
--include-classname='(Flex.*|PPNode.*|PointNode.*|Interaction.*)Test'
```
