# Parser dispatch and chemical records

[FormatCallbackTest](../validation/java/src/test/java/FormatCallbackTest.java)
checks the contracts visible through the public parser and callback types.
All input files are written in the test directory. The name provider is a
local fake installed for one isolated test and restored in a finally block.

- `xmlCallbacks` reads a CDXML file as bytes through the file entry point,
  parses the same text through SAX and replays the equivalent namespaced
  events through the parser's own handler. The replay splits two styled
  text spans into single characters at offset one with padding on both sides.
  They must match the XML entity and CDATA text after decoding. The callback
  must see both positions in order and one end of document. Each path must
  give a single bond from carbon-13 on the left to negatively charged oxygen
  on the right, with neither isotope nor charge leaking between nodes.
  The text check concerns callback contents only. CDXParser creates the
  molecule from chemical attributes.
- `compoundRows` compares an SD fixture with a DataWarrior table created
  with explicit structure and coordinate columns. Both must associate
  the correct identifier and multiline note with carbon-13 methanol and
  carbon-13 methylamine in that order. The expected atom numbers, isotope
  location and bond order are specified independently of the DWAR writer.
  SD field discovery consumes the input, so a second reader is opened
  with those names. The SD title is retained as the molecule name while
  the ID field names the row. The DWAR identifier names both.
- `groupWriters` reads two MOL2 records as a group, checks their identities
  and 1.4-unit atom separation, then checks group output against ordered
  single writes and independent atom labels, record boundaries and bonds.
  The base writer with only a reader implemented accepts an empty list
  and rejects both unsupported writes without changing the output prefix.
  The exception type is a Java observation. This test avoids relying on
  localized decimal text or Y and Z conventions. See [MOL2](mol2-entry.md)
  for those separate findings.
- `explicitNameSource` distinguishes the local and remote paths by giving
  the same sample name different isotope assignments. Explicit remote
  requests bypass a local hit. Unresolved batch positions stay null.
  No external service or name recognition algorithm is exercised.

## Verification

The four parameterless checks passed headlessly with assertions enabled
twice on 8b796f0e and once each on fca222ea, 4a80692d and the combined
union38 build on 2f7778c56. Evidence resolved 54 distinct public signatures,
17 previously unmapped. Static call counts exclude callbacks reached only
by virtual dispatch through the probe. Network downloads, native choosers
and demonstration programs are outside these controls.

A German-locale pin run passed all four checks. A separate test copy with
the replay charge neutralized, SD nitrogen replaced by oxygen, MOL2 spacing
changed to 1.7 and the explicit request redirected through local-first
resolution failed all four for the corresponding reasons. The upstream
source and fixtures in the suite were unchanged.
