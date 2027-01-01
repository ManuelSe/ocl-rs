# Tautomer enumeration across word boundaries

The [earlier suite](tautomer-state.md) checks up to five independent
acetaldehyde components. [TautomerSequenceTest](../validation/java/src/test/java/TautomerSequenceTest.java)
uses nine. A component can be in the aldehyde or enol form, so there
are 512 assignments to fixed atom indices. Chemically indistinguishable
permutations are deliberately counted separately in this representation.

## Enumeration

Prefix the input with zero through 15 single bonds in a disconnected
alkane. At each alignment require nine regions and 512 distinct masks,
then exhaustion. The same output container is reused. For each of
8,192 returns check that each pair of orders sums to three and the
alkane is unchanged. Check the input again after exhaustion.

The independent order model compares positions without packing words.
Compare the earliest 16-bond block with a difference. Within that
block the last differing position decides. At position 15 double
precedes single because its leading bit is the sign bit of a Java
integer. At all other positions single precedes double. This is an
iteration order contract derived from the implementation. It makes
no statement about the relative populations of the tautomers.

## Changing an existing key

Use the [package helper](../validation/java/src/test/java/com/actelion/research/chem/OrderKeyAccess.java)
to update the two bonds of one component per step. Follow a cyclic
binary reflected Gray code at offsets 0, 14 and 15. For all 1,536
steps restore a copy and check its full mask. Compare each edited
key both with a freshly encoded copy and with the initial state.
At offset 15 the first edited pair crosses a word boundary.

Both tests passed with assertions enabled and disabled on the pin,
parent 4a80692d, upstream 46b34fc3 and integration e5554acad.
Reversing the comparison operands fails the adjacent-order assertion.
The trigger is independent of any particular reaction mapper patch.
