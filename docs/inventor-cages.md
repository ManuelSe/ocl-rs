# Built-in cage drawings

[InventorCageTest](../validation/java/src/test/java/InventorCageTest.java)
checks the eight entries of the default template list. The source labels
the three families. The inventory of decorated forms is a pin
characterization. The following topology checks use only bond endpoints
after stripping any single pendant vertex.

* A carbon cube has eight trivalent vertices and six square faces.
* Adamantane has the graph of a tetrahedron with one vertex inserted
  on each of its six edges. Its four triangles become six-member cycles.
* The truncated icosahedron has 60 trivalent vertices and 90 edges.
  With pentagons and hexagons only, Euler's relation gives 32 faces.
  Counting both sides of every edge gives 12 pentagons and 20 hexagons.

A depth-limited simple path walk counts cycles up to length six,
starting from the least vertex in each cycle, in both directions.
The checks are necessary properties of these cages. They do not
prove graph isomorphism. Deleting a cage edge must change the counts.

The drawing scale is the arithmetic mean of 2D Euclidean bond lengths.
Negating X and scaling by three must reflect normalized X while
preserving normalized Y. An absolute allowance of 1e-12 in units
of mean bond length covers summation and rounding of these small
drawings. Normalization is recomputed after coordinate edits. A fresh
list retains its original coordinates and independent fingerprints.
Recomputing the same search index checks consistency only.

The supporting path test distinguishes local atom and bond slots,
including the unused end slot of a chain. A fragment containing a
divalent positive site and a negative site checks that charge records
use local indices. Changing the record must leave the molecular charge
unchanged. This tests bookkeeping and makes no claim about ion pairing.
