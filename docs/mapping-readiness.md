# Reaction mapping before neighbor preparation

[MappingReadinessTest](../validation/java/src/test/java/MappingReadinessTest.java)
checks [Reaction.isMapped](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/reaction/Reaction.java#L308-L354).
Run `python3 scripts/project.py test-java` after central registration.

## reaction-015 pending review

A single carbon on each side with the same positive label is mapped.
Building these molecules by hand and immediately checking the reaction
returns false on the pin. Preparing neighbors on only one side still
gives false. Preparing both gives true. The same problem occurs on fresh
reaction copies, merged copies and mapped [Reactor](reactor.md) output.
Conversely, after preparing neighbors, adding an unpaired mapped oxygen to
either side can leave the old count in use and give an incorrect positive.
The first maximum-label lookup in this last case deliberately follows the
edit. It returns the correct maximum even when the atom count is stale.

[ExtendedMolecule.getAtoms](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/ExtendedMolecule.java#L389-L402)
requires neighbor helpers. The public reaction predicate specifies no
caller preparation. Its sibling `isPerfectlyMapped` and both
`assign…AtomsToMapNos` methods ensure neighbors before reading this count.
The proposed change does the same on each visited side. Preparing helpers
can move plain hydrogen atoms to the end as in other OCL operations.
Using `getAllAtoms` directly would change which hydrogens are considered.

## Independent controls

* For 16 possible mapped subsets of a four-atom chain on each side,
  exactly 15 of the 256 combinations are mapped. A common nonempty
  subset suffices. Reverse product atom order, use sparse labels and
  automatic assignments and check the two inverse location tables.
* Compare missing, equal and unequal labels at four helper levels.
  Check an ordinary fragment before marking the same atom as excluded.
  Reject duplicate labels on either side and verify the respective
  validation error. A repeated catalyst label is irrelevant.
* Plain bonded hydrogen is suppressed even with a map label. Deuterium
  and tritium remain in the relevant atom count. Check retained mass,
  label and total explicit count after neighbor preparation.

## Verification and boundaries

The tracked PIN assertions preserve Java observations. A separate test
copy checks the corrected expectation. The five cases ran on pin
8b796f0e, release 2026.12.2 (fca222ea) and snapshot 4a80692d. Without
reaction-015 only `coldParticipants` fails under the corrected assertions.
With it, only that observation changes. On both newer builds, applying
reaction-012 separately or alongside this change gave the same result
for these cases and identical source in either order. The 20 suite runs
matched their expected outcomes. Ten additional `participantEdit` runs
confirmed the independent behavior of the maximum-label cache.

The Java 8 example produced the stated answer on all three original and
isolated builds, and on the two newer combined builds. On the patched
pin, 87 adjacent tests passed. Focused JaCoCo 0.8.13 covered all 28 lines
and 28 branches of `isMapped`. This says nothing about general mapping
quality or element correspondence. Direct participant edits after a
cached maximum lookup remain the separate reaction-012 case.

Local `python3 scripts/project.py verify` passed with temporary registration,
inventory and review input regeneration. Rust remains closed.
