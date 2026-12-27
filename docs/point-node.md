# Flexophore interaction records and visualization nodes

[PointNodeTest](../validation/java/src/test/java/PointNodeTest.java) exercises
[PPNode](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/descriptor/flexophore/PPNode.java)
and [PPNodeViz](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/descriptor/flexophore/PPNodeViz.java).
Use `python3 scripts/project.py test-java` after central registration.
The tracked observations use PIN. Separate assertions express the proposed
behavior. All eight discrepancies below await review.

## Controls and scope

* Ethanol has two saturated carbons and one oxygen. Benzene has six
  aromatic carbons. Pyridine has five and one aromatic nitrogen.
  Independently combine atomic number with hybridization shifted by seven
  bits and aromaticity at bit 12. Compare these identifiers, counts and
  carbon fractions with nodes built using the atom type calculator.
  Reverse ethanol and compare aromatic and Kekulé pyridine representations.
  These are hand-built groups of atom interactions. No grouping algorithm
  is inferred from them.
* Each record contains a three-byte little-endian ID and one frequency.
  Check exact bytes across byte boundaries, unsorted repeated input,
  explicit flat storage and two adjacent nodes in a distance histogram.
  Call `realize()` after adding. The argument to `read` omits the
  parentheses used in display text. Merging adds missing distinct types
  once and takes the union of original atom assignments.
* Hard point labels and soft interaction labels are checked separately.
  Mapping index, tracked index, similarity, marks, coordinate copies and
  the inclusive per-component tolerance of 0.00001 have direct controls.
  Position comparisons require two present positions.

## Findings

| ID | Test | Observation and proposed correction |
| --- | --- | --- |
| ppnode-001 | `copyFlag` | A realized oxygen node loses its heteroatom flag on plain copy. Overwriting it with carbon leaves the old flag. Copy the cache together with the bytes and mode. |
| ppnode-002 | `selfCopy` | Self-copy zeroes the records and clears visualization assignments. Return before replacing either source. |
| ppnode-003 | `serializedInteractions` | Java serialization retains visualization metadata but loses inherited chemistry. Serialize the superclass, mode and flag. Initialize an empty node for older streams. |
| ppnode-004 | `equalityContract` | Equal ID sequences with different frequencies occupy two hash buckets. Hash the same ordered IDs used by equality. Return false on null and unrelated operands. |
| ppnode-005 | `frequencyByte` | A record with 255 carbons and one oxygen gives negative infinity. Read unsigned frequencies, widen comparison products and reject occurrence 256 before mutation. |
| ppnode-006 | `distinctTypeOverflow` | The 128th distinct ID makes the count negative. Reject it while retaining duplicates at capacity. Packed descriptor readers require a positive signed count. |
| ppnode-007 | `negativeIdentifier` | Adding −1 stores 16777215, itself rejected as input. Reject negative IDs before packing and keep the existing upper bound. |
| ppnode-008 | `coordinateReset` | A cleared position breaks copying, display and both complete setters. Preserve absent coordinates and allocate when a full position is supplied. Component access still requires a position. |

The stream checks use only local synthetic data. Old streams lack
interaction records and cannot recover them. On all three builds the
combined change read the old atom assignments and accepted a new
interaction. Hash values may change. ID-only equality is retained.
Frequencies above 127 can change weighted ordering. Counts 1 through
255 were separately checked through descriptor encoding and decoding.

## Canonical order and limits

A private maximum lookup updates zero only when a nonnegative ID is
smaller. Changing this to a maximum-first order would affect existing
descriptor identities. To measure it, form 27 nodes from IDs 262, 390,
391, 392, 4358 and 4359. Use each once, each twice and all 15 distinct
pairs. For all 351 unordered pairs of nodes build a two-node
`MolDistHistViz` with one 80-byte histogram containing 100 at index 7.
Encode `getMolDistHist()` with `MolDistHistEncoder` for both input orders.
On each build both orders agreed. The eight proposed corrections
preserved every encoding. Changing only the maximum comparison from
less-than to greater-than changed 62 encodings per build. No public
maximum-first guarantee was found. This separate change is deferred.

## Verification

Pin 8b796f0e, release 2026.12.2 (fca222ea) and snapshot 4a80692d
each ran all 20 tests with both sets of assertions against the original,
each isolated patch and all eight together. Only the named test changed
for each isolated patch. Both patch orders produced identical source.
With flexophore-004 also applied, all 22 corrected tests including
NodeStorageTest passed on each build. The eight Java 8 examples were
checked against original, isolated and combined builds. Focused JaCoCo
0.8.13 on the pin covered 247/254 lines and 91/98 branches of PPNode
and 101/104 lines and 11/12 branches of PPNodeViz.

Local `python3 scripts/project.py verify` passed with temporary registration,
inventory and review input updates. Central discrepancy registration and
scientific review remain separate. Rust stays blocked.
