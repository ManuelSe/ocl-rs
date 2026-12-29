# Fragment pools and non-overlapping selections

[FragmentSolutionTest](../validation/java/src/test/java/FragmentSolutionTest.java)
adds six cases to the [mask representation checks](fragment-bit-array.md).
The [pinned implementation](https://github.com/Actelion/openchemlib/tree/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/properties/complexity)
uses a pool of 128-bit masks for bond fragments. The statistics package
also supplies a coverage comparator for non-overlapping solutions.
No in-tree application expanding those solutions was found.

## Independent checks

- Three pool slots must yield distinct indices. Exhaustion raises
  `CapacityReachedError`. Returning one slot must make one slot available
  with no bonds and no calculated hash. The other selections stay intact.
  Three rounds exercise full reset and reuse. An unsupported mask width
  is rejected. All changes to the static logging flag are restored.
- Index 31 contributes 2³² to the first long word. Indices 65 and 127
  contribute 2⁶² + 1 to the second. Copies retain the destination pool
  index. Membership is observed directly through `IBitArray`. The copied
  length and final text field are covered by bitarray-001 and bitarray-002.
- Hexane has four two-bond paths. Each identifies the same propane graph.
  The first path covers bonds 0 and 1. Starting one bond later shares
  bond 1. Starting three bonds later gives a disjoint pair, 3 and 4.
  Combining the disjoint paths covers four bonds while each component
  and the original single-path selection must still cover two.
  A local reflection call reaches `addSolution`, the package-access
  operation that updates the list, checked indices and union together.
  The standalone example uses only the public API.
- The XML control supplies a decimal mask length and the independently
  determined high bits for bonds 0 and 1. It recalculates the seed hash
  before writing and checks the container, IDCode, frequency, member
  list and checked indices on reading. These controls isolate the
  previously documented writer and copy issues.

## Pending findings

**overlap-001**. Constructing a solution adds the first fragment to a
mask shared with that fragment. The redundant addition invalidates the
precomputed hash. Creating an XML element then throws before the text
length field is written. Extending a copy also changes the parent and
seed coverage. This can make a previously disjoint choice appear to
overlap. Give each union its own mask, preserve the index, IDCode and
frequency, and update the hash after internal additions. Individual
fragment records and their copy constructor retain their existing
ownership behaviour. The proposed copy targets the only in-tree mask
implementation, BitArray128. External wider masks were not tested.

**overlap-002**. The checked index words determine equality. The fragment
record's object identity supplies the hash. A copy can compare equal but
be missed by a HashSet. The check looks for a violation across four
parent-copy pairs without assuming particular identity hash values.
The proposed hash uses the same words as equality. No key is modified
while stored. Mutating a checked index can still change the hash and
requires removing and reinserting the key.

## Verification

JUnit Console ran with assertions enabled and a 256 MiB heap. Each
standalone example was compiled for Java 8 and run in all nine
configurations below. Each changed only with its own correction.

| Configuration | Pinned observations | Corrected expectations |
| --- | --- | --- |
| Pin 8b796f0e | 6/6 twice | 4/6 |
| Comparison 4a80692d | 6/6 | 4/6 |
| Combined b0660c44 | 6/6 | 4/6 |
| Each isolated correction on comparison | — | 5/6 each |
| Grouped diff or both patches on comparison | — | 6/6 each |
| Both corrections on combined, either order | — | 6/6 each |

The grouped and separately applied changes produced identical source.
Including the earlier mask, pool, generator, pipeline and objective
controls gave 30/30 on the combined build with both changes. A separate
XML serialization and parse check on that build recovered bonds 0, 1,
126 and 127, both members and an equal checked vector with the same
hash. This end-to-end check included bitarray-002. No claim is made
that these two solution changes alone repair the earlier text format.
