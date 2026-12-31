# Ring digit position and implicit hydrogen

[RingMethineTest](../validation/java/src/test/java/RingMethineTest.java)
uses a five-membered O–CH₂–CH₂–NH–CH ring with fluorine on the methine.
Its four priorities are unambiguously F, O, N, H. It covers positions
excluded from the [patent comparison](grant-stereo.md). Atom maps are
permuted independently of priority.

The digit opening a ring reserves a neighbour position even when the
other atom is read last. At an initial bracket atom the virtual H is
first. In the other forms move it from second to last with two swaps.
The table gives the neighbour priorities and marker for the R hand.
The S hand uses the opposite marker.

| Forward traversal | Order | Reverse traversal | Order |
|---|---|---|---|
| `F[C@H]1OCCN1` | 1 3 2 4 | `F[C@@H]1NCCO1` | 1 2 3 4 |
| `O1CCN[C@H]1F` | 3 2 1 4 | `N1CCO[C@@H]1F` | 2 3 1 4 |
| `[C@H]1(F)OCCN1` | 4 3 1 2 | `[C@@H]1(F)NCCO1` | 4 2 1 3 |

Use the six permutations of map numbers 1, 37 and 999 across F, O
and N. For each map order use all six traversals, both initial hands
and either the same or the other hand for the product. Advance the
traversal by three and change digit 1 to %12 on the product. This gives
144 records. At direct read and after mapped export and reparse check
both roles, giving 576 participant checks per run. Verify the mapped
elements, all six edges, H count, absolute label and identity across
traversals. Opposite hands must give different IDCodes.

All six standalone runs passed on three builds with assertions enabled
and disabled. Substituting the closing digit's position when adding the
neighbour to the opening atom reversed R to S at the first CIP assertion.
