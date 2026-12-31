# Flexophore points, linker identity and histogram storage

[FlexophoreEntityTest](../validation/java/src/test/java/FlexophoreEntityTest.java)
and [FlexophoreDensityTest](../validation/java/src/test/java/FlexophoreDensityTest.java)
exercise public APIs on 8b796f0e. Both proposed corrections are pending
review. The upstream pin and accepted data remain unchanged.

## Point and linker controls

The synthetic N–C–C–O example assigns distinct point IDs, a linker ID
and original atom numbers. Both attachment records are checked against
the actual bonds in the molecule. The first atom on the linker depends
on the direction of traversal. Clearing original atom indices leaves the
attachment list intact. The returned point index list is a snapshot.

An independent 3–4–5 triangle places the endpoints 5 Å apart, so the
edge occupies bin 10 in the half-ångström histogram. Both the distance
and the reversed graph lookup are checked. The coordinate tolerance is
10⁻¹² Å for a Euclidean norm on small integer coordinates. All histogram
bytes, labels and memberships are exact. R-group points retain their own
interaction records. The IDCode and encoded coordinates are read back
as a two-atom fragment. Hard-point labels distinguish donor, acceptor,
charge sign, aromatic and aliphatic functionality.

The entity classes are public. No in-tree production consumer of
`FlexophorePoint`, `Linker`, `AtomIndexLinkerId` or `PPNodeRGroup`
was found. The graph is an explicit fixture. The active descriptor
path uses `PPNode` and `MolDistHist` directly.

### flexentity-001

Java compares a point by IDCode and ordered interaction types, and
a linker by IDCode and histogram bytes. Graph numbering, endpoints
and original atom indices are ignored. Setter order does not affect
equality. Changing the IDCode, an interaction or a bin must distinguish
the corresponding objects.

Both the supplied histogram and the getter expose the same live data.
For each of 80 peak positions, move a weight of 100 to the next bin via
each reference. Finish all edits **before** inserting the linker in a
set. In all 160 cases, an independently constructed equal linker misses
the set lookup on the pin and a second entry is accepted. Replacing or
appending a point interaction has the same effect. Separate controls
show that different histogram lengths bypass the comparison completely,
breaking transitivity, and a point with no assigned IDCode throws on
comparison with itself. The shorter histogram is a Java equality control,
outside the standard 80-bin descriptor format.

The proposal compares complete arrays, handles unassigned IDs and
recalculates hashes on lookup. It retains the linker hash formula.
The point calculation uses the ordered list hash recurrence over occupied
entries, independent of cached `IntArray` state. Numeric point hash values
can change. The public hash field is refreshed on calculation. Reading it
directly after array edits can still expose the previous value. Hashing
now takes linear work. Editing a key while stored remains unsupported.
The prior [integer buffer proposal](integer-buffer.md) alone did not
resolve either lookup failure.

## Histogram storage

`MolDistHistEncoder` delegates the edge stream to `DistHistEncoder`.
The independent node payload consists of three one-type nodes carrying
IDs 6, 7 and 8. Each count byte precedes three little-endian type bytes
and a frequency of one. One padding byte completes the final word.

For a single occupied bin at position p, the packed word is
`1 | (p << 6) | (1 << 13) | (100 << 19)`. Every position is checked.
The multi-edge controls use all cardinalities from 1 to 63, contiguous
entries or a stride of 17 modulo 80, and each possible edge of a
three-point graph. The 378 cases verify the raw edge codec, complete
descriptor, reverse edge access and re-encoding. Each distribution sums
to 100. The proposed reader and writer also run 102 cases covering
cardinalities 64 through 80.

### disthist-004

[PR 360](https://github.com/Actelion/openchemlib/pull/360) was opened on December 31.

The six-bit occupied-bin count wraps to zero at 64, which ends the
stream. A histogram containing 37 in bin zero and one in bins 1 through
63 returns all zeros. The run length has the same width. The all-ones
placeholder produced by `createWithoutCoordinates` for aminoethanol
causes an array bounds exception. The public descriptor handler returns
its failure object. These two reproductions run independently.

The proposed extension writes a count of 63 and a marker in the first
run position. Position 127 is outside the legal bin range. Its positive
length carries the remaining count, from 1 through 17. Real runs are
split at 63. A 64-bin consecutive distribution therefore starts with
the fields 63, 127, 1, 0 and 63. The test checks the entire first word.

**Compatibility requires a release decision.** The extension preserves
existing sparse bytes. Older readers reject new extended records at
position 127. They cannot safely exchange them with updated writers.
The draft leaves the shared Flexophore version at 5.0 for review.
A coordinated reader upgrade or version change should precede distribution.
Previously truncated records cannot reliably be recovered.

## Verification

Run JUnit Platform Console under Java 21 with `-ea -Djava.awt.headless=true`,
the compiled tests and the selected library on the classpath, and
`execute --select-class FlexophoreEntityTest --select-class FlexophoreDensityTest`.

- Eight pin characterizations passed on 8b796f0e, 2026.12.2, 4a80692d
  and prior combined build a2e01b91. Only `currentKeys` and `dense`
  failed their corrected checks before the patches. Isolated and joint
  fixes passed the corresponding corrected tests on both parent and
  combined builds. The 50 earlier creation, histogram graph and
  visualization helper cases passed with both fixes on the parent.
- The Java 8 examples changed from `true 2` to `true 1` and from
  `false` to `true`. Eight temporary changes to expected endpoints,
  labels, edges, interaction order, set membership, packed weight,
  frequency and count recovery caused all eight tests to fail.
- A separate compatibility sweep used Java Random seed 978234.
  Repeatedly shuffle one list initially containing 0 through 79. For
  each cardinality from 1 to 80, generate ten distributions by assigning
  one count to each selected bin and distributing the remainder to 100
  uniformly among those bins. Test all three positions among edges
  (0,1), (0,2), (1,2), with the other edges concentrated at bins 7
  through 9 respectively. All 1,890 sparse records were byte-identical
  to the parent. Both patched builds agreed on all 2,400 records and
  restored their full graphs. All 510 dense records were rejected by
  the previous reader and returned its handler failure object.
- The focused Evidence scan identified 103 public call targets, including
  56 previously unmapped calls. Full-suite integration is separate.
