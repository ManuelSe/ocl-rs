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

## CCD development records

Use the [frozen projection](ccd.md) and a fresh output directory per run.
The isolated build is the parent at 4a80692d plus ring-004.

```sh
input=reports/local/ccd-merged208/reference.jsonl
python3 scripts/ccd_shortcuts.py "$input" reports/local/ccd-rings-pin
python3 scripts/ccd_shortcuts.py "$input" reports/local/ccd-rings-isolated --jar "$isolated"
python3 scripts/ccd_shortcuts.py "$input" reports/local/retry-60C --retry 60C
```

[CcdShortcuts](../validation/differential/CcdShortcuts.java) uses the
mmCIF heavy graph, excluding H, D and T. Distances are computed independently
by Floyd–Warshall. For every returned cycle the test compares the shorter
arc between each pair with the graph distance, varies the start and
direction and checks the largest accepted size. Atom numbering is then
reversed and the procedure repeated. This tests the treatment of returned
cycles. It cannot establish that enumeration is complete. The 10,569
reserved entries remain unused.

| Observation | [Pin](../reports/ccd-rings-pin.json) | [Isolated](../reports/ccd-rings-isolated.json) |
|---|---:|---:|
| Completed within the worker budget | 41,840 | 41,841 |
| Timeouts out of 41,857 | 17 | 16 |
| Incorrect maximum in original order | 128 | 0 |
| Incorrect maximum in reversed order | 154 | 0 |
| Incorrect in either order | 206 | 0 |
| Traversal-dependent decisions | 457 records | 0 |
| Reported maximum changed after renumbering | 145 | 15 |

All 41,840 common records agreed across builds on cycle counts,
shortcut counts, distance-based maximum and number of traversal checks
in each order. The 15 residual changes all reached the enumeration
limit of 1,024 in both orders. The collection may slightly exceed
that limit before stopping. A separate proposal would need evidence
of a violation of the bounded enumeration contract.

The watchdog allows ten seconds per two-order record. A timed-out
worker is replaced and its record kept in the denominator. Repeats
can cross that boundary. Separate 90-second retries on both builds
completed ten of the 17 pin timeouts, with no incorrect maxima and
one traversal-dependent pin result. The same seven remained unresolved
on both builds (60C, A1JAD, C8L, CWO, GXW, JGH, OSW).

As a cross-check, parse the paired SDF records with MolfileParser,
prepare cHelperCIP and call new RingHelper(m).getLargestRingSize().
For 0GX, 0HK, 0JZ, 0U8 and 0UE the pin, 2026.12.2 and parent returned
7, 7, 19, 11 and 15. The isolated and combined builds returned
6, 6, 18, 10 and 14. The seven-member perimeter in 0GX admits a
shortcut. These examples corroborate the graph test using a second
input format. The SDF reader and helper arrays are both OCL code.
