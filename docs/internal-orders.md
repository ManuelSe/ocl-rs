# Isolated ordering and incoming fragments

These fixtures promote the [earlier supplemental checks](graph-identity-gaps.md)
and add direct tests in the reaction mapping package. A call made by
a test helper shows that the record can be executed. Reach through
public canonicalization or reaction mapping is a separate question.

## Order and traversal

[IdentityOrderTest](../validation/java/src/test/java/IdentityOrderTest.java)
uses a [package helper](../validation/java/src/test/java/com/actelion/research/chem/IdentityOrderAccess.java)
and ordinary arrays to supply an independent ordering.

* The first mirror candidate is already in use. For 25 nonempty option
  lists, a cursor returns the suffix in order and continues to return
  −1 at exhaustion. Repeated availability checks leave the position intact.
* The parity comparison uses type, group and descending rank. The
  36 inputs use two atom indices. All 1,296 ordered pairs are compared
  with a tuple order that ignores the atom index, including ties.
* For the group comparator, 32 sorted subsets and two vectors with
  repeated ranks give 1,156 ordered pairs. Length takes priority, then
  the first different rank in ascending order. The rank arrays are
  synthetic and the owner molecule's ID is checked after the comparisons.

The pin allocates a branch array in CanonizerMesoHelper without
constructing these cursor records. The two comparator classes also
lack an active sort on these paths. They are distinct from the
[relative group defect](group-order.md). A discarded mutation changing
parity priority to ascending order fails the tuple test.

## Reaction mapping records

[IncomingRecordTest](../validation/java/src/test/java/IncomingRecordTest.java)
compares 256 ordered pairs of reactant and product indices against
a mixed-radix key. Reversing the ordering of the lower product index
fails that comparison.

The [incoming fragment helper](../validation/java/src/test/java/com/actelion/research/chem/reaction/mapping/IncomingAccess.java)
also applies the internal rule record directly. The incoming path has
a carbonyl carbon, an oxygen-18 double bond, a methylene carbon and
an ether oxygen. It joins mapped nitrogen and carbon atoms. The carbon
already has a fluorine neighbor. A chlorine exclusion, when present,
must stay outside the copied fragment. All 32 combinations of root
atom, bond insertion order, exclusion and target renumbering are
checked against the expected seven-atom tree. This includes bond
orders, connectivity, isotope retention, unmapped internal atoms and
the original mapping labels on the source.

The call to RuleIncomingFragment.apply inside ChemicalRule is commented
out on the pin. No production path was enabled. Neither this test nor
the isolated constructor call establishes that ordinary reaction
mapping introduces a fragment. The five focused tests passed on pin
8b796f0e, parent 4a80692d, master 46b34fc3 and combined e5554acad with
Java assertions enabled and disabled.
