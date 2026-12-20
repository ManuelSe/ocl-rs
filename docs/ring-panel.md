# Ring topology panel

[RingPanelTest](../validation/java/src/test/java/RingPanelTest.java)
builds 242 synthetic all-carbon, single-bond graph cases on the 8b796f0e
pin. Each case runs in two index orders, both intact and with the first
input edge removed after warming the full ring helpers. Reversing both
vertex numbering and bond insertion order moves the deletion to the
opposite end of the bond array. That gives 968 builds per run.

## Independent cycle predictions

- **Fused and bridged** uses three internally disjoint paths between
  two endpoints. Their lengths satisfy 1 ≤ a ≤ b ≤ c ≤ 9 and b ≥ 2.
  Each pair forms one simple cycle. The 36 triples with a = 1 share a
  bond and the other 120 have three bridges. Cutting the first path
  leaves exactly the cycle formed by the other two.
- **Spiro, linked and disconnected** pairs cycles of sizes 3, 6, 7, 8
  or 14 with sizes 4, 7, 8 or 18. They share one vertex, connect by
  one or three chain bonds, or occupy separate components. In all 80
  cases a simple cycle cannot cross between rings without revisiting
  a vertex. Cutting the first cycle leaves only the second.
- **Prism cages** use polygons of size 3 through 8. A prism has 3n
  edges and 2n vertices, so its cycle space has dimension n + 1.
  Each side face has a unique bottom edge, making the n sides and
  the top independent. Enumerate all nonempty exclusive-or combinations
  and keep connected subgraphs with degree two at every used vertex.
  On the cube this yields six squares, sixteen hexagons and six
  Hamiltonian cycles. Removing an edge discards exactly the cycles
  containing it.

For each atom and bond, the minimum containing cycle length gives the
predicted ring size, with zero for no cycle. The simple helpers only
consider cycles through size seven. The full helpers include larger
sizes but their explicit ring list still ends at seven. Both lists must
match the complete predicted small cycle edge sets without duplicates.
The test also checks normalized traversal, atom and bond correspondence,
ring bond degree, and the ring system reachable from each atom through
cyclic edges alone. Aromatic-only traversal must be empty.

## Evidence and limits

Run `python3 scripts/project.py test-java` after setup. On 2026-12-20
all three methods passed twice in separate JUnit runs with no skips.
In a temporary copy, lowering the expected enumeration cutoff from seven
to six made all three methods fail. This was an oracle sensitivity check,
separate from the upstream mutation suite.

All comparisons are exact and use zero-based indices. The panel covers
topology only. It makes no claim about physical strain, conformer
feasibility, aromaticity models or dense graphs near the ring count cap.
