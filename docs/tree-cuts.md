# Tree cuts and fragment graph preparation

[TreeCutTest](../validation/java/src/test/java/TreeCutTest.java)
adds eight cases to the [tree descriptor](tree-descriptors.md) and
[fragment search](fragment-tree-search.md) checks. The
[pinned descriptor package](https://github.com/Actelion/openchemlib/tree/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/descriptor)
contains both tree matching and the separate fragment fingerprint buffer.

## Independent controls

- The branched tree has edges (0,1), (1,2), (3,1), (2,4). Cutting
  the first edge and starting at 1 leaves 0 outside the selected side.
  The breadth-first list includes the incoming edge, then both child
  edges of 1 and the edge to 4. Their parent indices are −1, 0, 0, 1.
  Cutting both child edges leaves only 1 in the extension. One subtree
  contains 2 and 4, the other contains 3. The two stored edge directions
  require opposite cut directions.
- On a three-node path there are three singletons and two connected
  pairs. With different unit features, matching the path against itself
  should put both same-direction corresponding cuts first. The priority
  array stores negative scores in ascending order. For supplied match
  sizes (0.5, 0.5) and (2, 1), similarities 1 and 0.25 receive weights
  1 and 3. The result is 0.4375. The size setter correctly updates the
  weight and no change is proposed.
- Two triangles sharing a spiro atom give two smallest rings for that
  atom and one for each other atom. The atom-to-node map must retain
  both memberships. A separate triangle with a bridge and an isolated
  vertex has two edge blocks. An instrumented graph delegates the
  recursive calls to the original implementation and counts visits.
- Simple fragment encodings are written out by hand. Methanol uses an
  oxygen root and a carbon neighbour with a single bond. Formaldehyde
  changes the last byte to 2. Cyclopropane uses one closure, two carbon
  children, two single bonds from the root and a closure between graph
  indices 1 and 2. These literal bytes are passed to the existing hash
  utility with seed 13 and masked to 11 bits. This checks the graph
  representation and fingerprint placement. The hash utility is shared.
  Reversing bond order, reusing the graph and the three connected fragment
  sizes in the full fingerprint are checked.

## Pending findings

**ptree-012**. The incoming edge is included in the traversal as a
placeholder. The fast enumeration treats its zero as a request to add
both nodes. The full enumeration starts at the head and skips that edge.
The proposed fast pass uses the same boundary. For both directions of
each edge in the five-node tree, ethanol and CCN(CC)CCO, the test builds
the extension and remaining nodes by walking away from the head.

Both TreeMatcher and FragmentPTreeSearch rank candidates using the fast
pass before examining selected cuts in full. To measure sensitivity,
create fresh DescriptorHandlerPTree descriptors for each pair of these
40 SMILES, including self-pairs. Evaluate both orders and compare scores
at seven decimal places before and after the change.

```text
CCCCC CCCCO CCCNC CCOCC CCNCC OCCCO COCCO CCOCN CCNCO NCCCN CCCCCC
CCCCCO CCCOCC CCOCCO OCCNCO CCNCCO CCOCCN CNCCCO CCCCCCC CCCCOCC
CCNCCCO CCOCCCO CC(C)CCO CC(C)CCN CCC(C)CO CCC(N)CO CC(O)CCN CC(C)COC
CC(=O)NCCO COCCOCCO CCCNCCCO CCOCCNCCO CCN(CC)CCO OCCNCCO CCOCC(C)CO
CC(=O)NCC(=O)O OCCOCCOCCO CN(CCO)CCO CC(C)NCC(O)CO CCCCCCCCCC
```

Of 820 pairs, 14 differed on 4a80692d and 13 on b0660c44. All self
comparisons remained 1. On 4a80692d the score against CCN(CC)CCO rose
from 0.6405133 to 0.6616483 for CCCCC and fell from 0.7629156 to
0.7371065 for CCOCC. These observations show ranking sensitivity.
The independent expectation is node membership. The panel establishes
no optimal numerical similarity and no guarantee about changed hit lists.

**fragmentgraph-001**. The direct constructor and reusable buffer call
`isDelocalizedBond`, which requires ring helpers. Neighbour helpers
alone leave the previous ring state visible after deleting bond 5 from
benzene. Bond 0 is then an acyclic double bond. It still hashes as a
delocalized bond (1289) until rings are refreshed (218). Fresh and
copied ethanol also expose a null ring set. Reuse from ethane can
overrun the atom map when the atom count is read before helper creation.
The tests cover the direct constructor, an empty buffer and one reused
from a smaller molecule, each with no prior helpers, neighbours, rings
or CIP. Ensuring rings before reading counts resolves all three cases.
DescriptorHandlerAllFragmentsFP already prepares rings in its normal
path. No handler failure or encoding change is claimed.

## Verification

JUnit Console ran with assertions and a 256 MiB heap. Both Java 8
examples were checked on all eight configurations. Each changed only
when its own correction was present.

| Configuration | Pinned observations | Corrected expectations |
| --- | --- | --- |
| Pin 8b796f0e | 8/8 twice | 6/8 |
| Comparison 4a80692d | 8/8 | 6/8 |
| Combined b0660c44 | 8/8 | 6/8 |
| Each isolated correction on comparison | — | 7/8 each |
| Both on comparison | — | 8/8 |
| Both on combined in either order | — | 8/8 each |

Both patch orders produced identical sources. An initial related run
used the pinned signed-minimum expectation against the earlier assignment
correction and failed just that case. With the existing assignment-001
correction test, all 100 tests in the eight tree, search, assignment
and descriptor suites passed on the combined build with both changes.
