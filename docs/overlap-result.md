# Reaction overlap on short chains

[ReactionOverlapTest](../validation/java/src/test/java/ReactionOverlapTest.java)
checks the selected fragment and both participant indices. A
[test bridge](../validation/java/src/test/java/com/actelion/research/chem/reaction/OverlapResultAccess.java)
in the reaction package reaches all eight public operations on the
package-private `CommonSubGraphHelper.Result`. Its visibility is unchanged.

For a path of single bonds, every connected subgraph containing a bond is
a contiguous window. Enumerate these windows directly on the input strings,
identifying reversals. Intersect each reactant and product pair and retain
all longest matches. Walk the returned graph from an endpoint and require
the correct neutral elements, single bonds, degrees and complete traversal.

* Sixteen arrangements of CCCO and CC against CCCOC and CCN vary both
  participant positions and both long-chain directions. Only CCCO matches
  with four atoms and three bonds.
* Eight arrangements of NCCCON and OCCCOC reverse the paths and exchange
  sides. The same maximum lies strictly inside both chains.
* Three ties separate maximum size from the Java choice of first reactant
  and then first product. Two empty sides tested separately and one pair
  with disjoint elements yield no match.
* A separate record checks independent index updates, the diagnostic text
  and mutability through the supplied molecule reference.

All four tests passed with assertions on and off at 8b796f0e and on the
combined build a636c60c. Two isolated negative controls used disposable
copies of the pinned helper. Replacing oxygen with nitrogen in the returned
fragment preserved its size and failed all three search tests. Replacing
`max < na` with `max <= na` failed only the tie test in both modes.

These synthetic graph cases use a fresh searcher and no exclusion mask.
They do not establish atom mapping, ring, stereo or disconnected input
behavior. The choice among equal maxima is a Java observation.
