# Matched molecular pair fragments

[MmpFragmentPanelTest](../validation/java/src/test/java/MmpFragmentPanelTest.java)
checks [MMPFragmenter](../upstream/openchemlib/src/main/java/com/actelion/research/chem/mmp/MMPFragmenter.java)
and the size index in [MMPUniqueFragments](../upstream/openchemlib/src/main/java/com/actelion/research/chem/mmp/MMPUniqueFragments.java).
A key is a fixed part of the molecule. A value is the substituent or linker
being exchanged. The nine tests resolved 53 distinct public calls, 38 of
which were absent from the pre-integration test map. The focused JaCoCo
run entered all 53, including all 33 mapped MMPFragmenter callables
across the outer class and its two record types.

## Inputs and independent checks

All molecules are synthetic, connected and use implicit hydrogens.
The fragmenter may modify its input during hydrogen removal. Each
independent operation starts with a fresh molecule. The first index
request controls generation of hydrogen variants. As in
[MMP](../upstream/openchemlib/src/main/java/com/actelion/research/chem/mmp/MMP.java),
requesting capped fragments first is paired with the false flag.
Explicit generation appends variants to the existing index.

- **exhaustiveChainCuts** uses carbon chains of 2 through 14 atoms.
  Every non-ring single bond is eligible, including terminal bonds.
  A cut after atom count i splits n atoms into i and n − i. Each side
  of at least four atoms qualifies independently as a key. For cuts
  i < j, require i and n − j to be at least four and expect j − i
  atoms in the value. Compare multisets of cut positions and decoded
  sizes, retaining symmetric duplicates. Count actual atoms separately
  from the advertised value size. The markers are # on single-ended
  fragments and #1 and #2 on the linker.
- **ringAndHydrogenOrbits** checks exclusion of ring and double bonds.
  All benzene or cyclohexane positions are equivalent for a single H
  replacement, producing one row with six source indices. Reversal of
  pentane gives the three orbits {0,4}, {1,3}, {2}. Whole-molecule
  variants use bond index −1 and the labelled R–H value.
- **cappedFragmentsAndMetadata** checks deduplication and hydrogen
  capping against clean chains. The pin stores two capped entries from
  pentane, including a three-carbon entry because that separate cache
  applies its cutoff before removing the attachment point. The ordinary
  key filter uses four real atoms. Record metadata includes ordered
  midpoint coordinates, key and value indices, and chemical space sizes.
- **byteControl**, **singleCutCounts** and **orientationControl** separate
  ordinary cases from the three discrepancies. All comparisons are
  exact. Internal map iteration order is irrelevant.

## Pending discrepancies

**mmp-001 · byteExport.** For a single cut the getter reads a second
key. For double cuts it requests a third. The first single-cut row of
pentane already raises ArrayIndexOutOfBoundsException. With no eligible
heavy-atom bond, benzene's hydrogen variant is silently omitted.
The candidate encodes exactly the available key strings and value in
UTF-8 and refreshes the byte list when new rows are added. Checks cover
both overloads, optional variants and empty results.

**mmp-002 · variableSize.** For nonane cut around the middle carbon,
the two four-atom keys and the one-carbon linker must account for nine
heavy atoms. The pin reports 4 + 2 + 4. Both fragmentation and the
standalone size index subtract one marker from the encoded atom count,
even when the linker has two. The standalone index also counts H as one
when only the R–H IDCode is provided. MMP already passes zero explicitly
for that record. The proposed change excludes both linker attachments,
uses known counts during index construction and counts heavy atoms
directly in the ID-only overload.

A local export check used butane through hexane, nonane, dibutyl ether
and dibutylamine. Both files contained 20 unique fragments, 42 fragment
rows and 42 matched pair rows. Three linker sizes and six pairs of size
columns changed from two to one. The records matched after normalizing
those fields and ordering. Existing files retain their recorded counts.
The ID-only path now requires decoding the fragment. Large-scale timing
and migration of previously exported datasets remain open.

**mmp-003 · swappedAttachments.** The reader joins key 0 to marker #1
and key 1 to #2. The independent oracle walks each linear key from its
marker and the linker from #1 to #2. Reverse the first key, concatenate
and orient the resulting path from fluorine to chlorine. X represents
chlorine in the test. Swapping only the terminal atom indices or only
the two cut bond indices changes FCCCCNCCCCl to FCCCNCCCCCl. Swapping
both cancels the error. The outer fragments are discovered in atom
order while the numbered markers follow cut order. Pairing each outer
component with the original cut before canonical orientation restores
the input. A local sweep with Java Random seed 0xced9 per molecule
permuted four linear molecules 100 times each. Of 2,200 double cuts,
497 reassembled incorrectly before the change and zero afterward.

## Reproduction and limits

Run `python3 scripts/project.py test-java` after integration. The focused
JUnit selection was `execute --class-path <tests>:<jar> -c MmpFragmentPanelTest`.
The nine tests passed twice on 8b796f0e and on 24c640de and 8172df5a.
Raising the oracle's minimum left key size to five caused a failure.
The corrected expectations failed in all three discrepancy tests against
the pin. Each isolated patch passed its test and control. The combined
changes passed all nine corrected tests on each revision. No claim is
made about disconnected structures, stereochemical reconstruction,
isotopic hydrogen, measured activity changes or clinical significance.

### Follow-up controls

[MmpMassPanelTest](../validation/java/src/test/java/MmpMassPanelTest.java)
separates isotope retention from heavy atom counting. Hydrogen, deuterium
and tritium are excluded from size. The hydrogen replacement cache still
allows for one attachment marker. Carbon-13 and metal atoms remain counted.
Disconnected salts are outside this panel.

For mmp-003, 115 of 696 cases disagreed before correction and zero
afterwards. Applying the revised size threshold selected 660 cases, all
of which passed. The separate byte comparison covered 459 cases.
