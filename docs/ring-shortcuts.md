# Ring shortcuts and order

[RingShortcutTest](../validation/java/src/test/java/RingShortcutTest.java)
checks RingHelper directly and through getLargestRingSize. Run
`python3 scripts/project.py test-java`.

Consider a cycle with n vertices and a single chord crossing s boundary
edges, with 2 ≤ s ≤ floor(n/2). Its three simple cycles have lengths n,
s+1 and n−s+1. The perimeter admits a shortcut through the chord.
Neither shorter cycle does, because the only alternative replaces
the shared edge with a path of length at least two. The largest cycle
with no shortcut therefore has length n−s+1.

The panel enumerates n from 4 through 11, all spans, n chord starting
points, n initial bond positions and two insertion directions. This gives
3,060 cases. All three cycles are found each time. The direct call
also varies the starting point and direction of the supplied perimeter.
The tests assert the individual results as well as the two totals.

At 8b796f0e, there are 128 errors in the largest size and 128 misses
in direct checks. For odd perimeters with a triangle attached, the two
final positions can be missed. For a five-cycle with chord 3–0, changing
the start from 0 to 3 changes false to true. The reported largest size
is 5. The same result was seen at 2026.12.2 and 4a80692d. Neighbours
and CIP are current. A different preparation order is unnecessary.

The draft checks each unordered pair against the shorter arc length.
Both orders give true and the largest size is 4. Simple cycles and an
outside path tied with the shorter arc remain accepted. Both this
change and the [list filter](subsumption.md) were overlaid on the
unchanged pin. All 72 selected tests passed. The extra pair checks
may cost time on large rings. The size cap and ring perception are
unchanged. No other production caller of getLargestRingSize was found.
