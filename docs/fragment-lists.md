# Fragment list membership and persistence

[FragmentListTest](../validation/java/src/test/java/FragmentListTest.java)
covers `chem.mcs.ListWithIntVec`, `ContainerListWithIntVec` and
`chem.properties.complexity.ListWithIntVecIdCode`. Exhaustive atom fragment
generation and the unique fragment estimator use equal-width pooled copies.
The caller supplies a count of 32-bit words. Bit zero belongs to the final
word. The parallel list records first insertion order and equality compares
membership at the same width. Tests explicitly refresh the hash after edits.

* A Java linked set provides the oracle for 8,192 insertion attempts
  over 64 sets. Sorted display, insertion order, duplicate rejection,
  overlap, union, pool growth, reset, and independence after copying are
  checked separately. Persistence exercises sign bits at 31, 63 and 95
  and the neighboring words. IDCode text is opaque in this test.
* **fragmentlist-001** records two forms of destructive copying.
  Clearing an aliased input loses the data. Copying the leading word
  from a wider source can list index 2 with no membership bit. Copying
  in the reverse direction clears the bits before an array exception.
  Rejecting unequal widths before writing preserves both objects and
  is a deliberate behavior change for external callers.
* **fragmentlist-002** checks null and unrelated object comparisons.
  Equality with the IDCode subclass continues to use the vector alone.
* **fragmentlist-003** uses a stream that signals any read after
  the first EOF. A tab is required to terminate the IDCode. The current
  loop appends the EOF value and reads again. The proposed exception is
  an IOException subtype, within the declared contract.

All three Java examples were run on 2026.12.1, 2026.12.2, 4a80692d,
isolated fixes and a combined build. The proposed corrections leave
container ownership and complete record bytes unchanged. Behavior after
duplicate returns to the pool and concurrent access remain untested.
