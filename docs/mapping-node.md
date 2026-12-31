# Mapping nodes and walker reuse

[MappingNodeTest](../validation/java/src/test/java/MappingNodeTest.java)
uses a [test-only helper](../validation/java/src/test/java/com/actelion/research/chem/mcs/MappingNodeAccess.java)
in the package of `PossibleMappingsFrag2Mol`. It exercises both constructors
and all 16 public methods of this package-private class. A node keeps its
processing index. Candidate indices are printed in insertion order and
removed in reverse order. Clearing candidates leaves the fragment index,
parent, children and ring closures intact. Before a new query each node
is reset separately. The checks stay within capacity and never poll an
empty stack. The diagnostic text records pin behavior.

One walker alternates the O–C–N triangle and open O–C–N path on three
single-bond graphs. Each search starts with CIP helpers prepared. The
[tree-walk oracle](tree-walk.md) is specialized to the 24 injections
from three vertices into four. Check element labels and every required
edge, allowing extra target edges. The returned indices must give one
of the allowed mappings when any exist. Every mapping uses the only
oxygen and nitrogen, so at most one can be chosen without overlap.

| Target | Triangle embeddings | Path embeddings |
| --- | ---: | ---: |
| O–C–N triangle with a carbon attached to N | 1 | 1 |
| Four-cycle with O opposite N | 0 | 2 |
| Four-cycle with O adjacent to N | 0 | 0 |

The six query orders and 24 target orders give 864 searches. All three
tests passed with Java assertions enabled and disabled on the unchanged
pin 8b796f0e and combined proposals a636c60c. Three temporary source
changes were detected individually. Reading the first candidate returned
11 instead of 2, a full reset in place of a candidate reset lost fragment
index 5, and ignoring ring closures produced a spurious match. These
connected fixtures leave the earlier [walker findings](tree-walk.md)
under review.
