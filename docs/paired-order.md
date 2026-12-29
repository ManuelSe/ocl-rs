# Paired sorting, stream ranks and cluster cuts

The bundled Smile sort routines support column indexing for regression
trees and paired rank correlation. Selection also supplies the subtree roots
for hierarchical cluster cuts. Both findings below are pending review.
The Java observations use `PIN = true` and keep corrected behavior separate.

## Ordinary controls

[PairedOrderTest](../validation/java/src/test/java/PairedOrderTest.java)
exercises every public QuickSort overload. For prefix lengths 0 through 19
a JDK sorted copy gives the key order. Original row tags must occur once,
track the corresponding keys and remain in place outside the prefix.
A descending comparator on non-comparable tags returns differences of
varying magnitude. Duplicates are allowed to change relative order.
Column sorting checks the full permutation and the unchanged input matrix.
The signs of zeros are compared against their own source rows without
imposing a tie order. NaN ordering and aliasing keys with their payloads
are outside the tested contract.

For lengths 1 through 19, QuickSelect uses ranks floor(n/4) and floor(n/2)
in all four representations. The latter is the upper middle entry for even
lengths. Every integer rank also checks both sides of the partition and the
retained multiset, complementing [large ranks](large-ranks.md).

[StreamingRanksTest](../validation/java/src/test/java/StreamingRanksTest.java)
builds and drains max heaps with the documented parent index k/2, an
inclusive upper bound and slot zero reserved. Sizes 1 through 32 test
integer, float, double and comparable elements against a sorted copy.
The public sift methods follow this convention.

## Findings

**smileheap-001** covers two paths in IntHeapSelect. With capacity three,
the initial heap leaves the third element out of the parent traversal.
After 1, 2, 3, the reported maximum is 2. Adding zero therefore retains
0, 1, 3. The last index n−1 has parent floor((n−1)/2) under the existing
child rule, even when the traversal finishes at slot zero. Separately,
get(0) on a partial stream can read an unused buffer slot. Ranks must
refer to observed values only. No k-th value is required from peek before
the heap fills.

Single linkage on a line joins components across the smallest unused gap.
For (0, 2, 6, 9, 14, 21, 27, 28) the successive gap sizes are 2, 4, 3, 5,
7, 6, 1. A cut to k groups joins points across gaps at most 8−k. At k = 7,
the pin also merges 0 with 2, leaving six groups. Two input orders, both
cut overloads and every k from 2 through 8 check pair membership independently
of the labels. Recutting a tree may change the assigned groups. The proposed
heap correction leaves the tree and merge heights unchanged.

**quicksort-001** concerns the midpoint expression also seen in
quickselect-001. When low + high exceeds the maximum signed integer, a
signed shift can select a negative index. The expected value uses
low + floor((high−low)/2). Both immediate sides of the addition boundary
are included. For an interval from 750000001 through 1499999999, the
expected index is 1125000000 and the observed one is −1022483648.

The isolated class loader supplies the lower bound in each compiled loop,
passes the prefix length and returns the first swap index before array
access. All eleven loops are checked at six bound pairs. This measures the
compiled arithmetic only. No full sort of a billion-element array was
attempted and ordinary molecular inputs at this scale are unlikely.

## Verification

JUnit Console passed 6/6 twice on 8b796f0e and 6/6 on each of 2026.12.2,
4a80692d and union32. Corrected checks failed only stream and pivot on
the pin, parent and union32. The isolated Java 8 patches passed 2/2 and
4/4. Combined tests with QuickSelectLimitTest passed 8/8. All six
deliberately incorrect assertions failed. The heap example reproduced and
passed after correction. The sort example illustrates both shift expressions.

A separate sweep used Java Random(316), 50 replicates at each size from
3 through 22, descending Fisher–Yates shuffles of gaps 1 through n−1 and
a second shuffle of the cumulative positions including zero. Every k from
2 through n was compared with the components defined by gaps up to n−k.
Continuing that generator, 100 streams of 70 integers from −15 through 15
at each capacity 1 through 25 were checked after every full-heap insertion.

| Mismatches | Original pin, parent and union32 each | Isolated and combined corrections each |
| --- | ---: | ---: |
| Single-linkage cuts | 177 / 11500 | 0 / 11500 |
| Heap maxima | 8390 / 145000 | 0 / 145000 |
