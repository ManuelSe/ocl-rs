# CDX text, transfer data and resolver dispatch

[DrawingSyntaxTest](../validation/java/src/test/java/DrawingSyntaxTest.java)
creates all fixtures locally. The tests are isolated because two methods
temporarily replace Java globals. Both globals are restored in finally
blocks. No external name service, system clipboard or remote documents
are required.

## cdx-015 · preserving XML text

The binary fixture follows the [CDX field controls](cdxml-import.md).
The node warning (0x0010) and styled text (0x0700) have a zero style
count followed by UTF-8 bytes. The drawn graph has carbon-13 joined to
oxygen by one single bond. The converter's prologue is checked, then
only the in-memory CDXML root is passed to a JDK DOM reader and to
the OCL SAX path. DOM checks the original attribute and text independently.
The SAX callbacks collect text, coordinates and the warning delivered by
CDXParser. Plain, non-ASCII and mixed CDATA labels are included.

- `attributeText` checks warnings containing a less-than sign, ampersand
  and double quotes. The converter uses backslash quoting and the DOM
  reader rejects the resulting XML.
- `attributeFidelity` checks a Greek letter, backslash, tab and both
  line endings. These are converted to literal escape sequences. The
  proposal preserves Unicode and backslashes, escapes XML delimiters
  and uses character references to preserve attribute whitespace.
  Public `esc` and `escUnicode` still provide their original quoting.
- `textBoundary` checks a label containing `]]>`. This sequence is
  forbidden in plain XML character data. The pre-existing split works
  when `&` or `<` also occurs. The proposal invokes the same split
  whenever the terminator occurs.

An initial check assumed every warning left the carbon element intact.
`CDXMLParser.checkWarningOK` accepts a valence warning, but assigns
element zero for an unrecognized warning. With an ordinary heavy-atom
pair the horizontal distance is normalized to 1.45. A pair with element
zero uses the fallback distance 1.0. The independent plain warning
controls exercise both paths. The XML change preserves this parser
policy, carbon-13 mass, oxygen, bond count and order.

Diagnostics are exercised with a local SAX exception and captured
standard error. The converter's demonstration main is outside this
scope. The JavaScript XML reader and historical CDX font encodings
remain untested.

## Name and structure transfers

- StructureNameResolver is checked unconfigured and with a local fake
  implementing all three callbacks. An ethanol hit ends locally, an
  acetic acid miss uses the fallback and an unknown name returns null.
  A single batch preserves a duplicate and a missing middle entry.
  No resolver callback delegates to an installed provider.
- StructureTransferData exposes its constructor references. A Java
  serialization round trip of the test's own bytes preserves labelled
  methoxide, charge and metadata even when the original is subsequently
  edited. Default and absent density, purity and comment are checked.

## Focused verification

JUnit Console with assertions enabled and `-c DrawingSyntaxTest` passed
8/8 on pin `8b796f0e`, comparison `4a80692d` and combined `a67524ad`
with original expectations. Each also passed 8/8 after patching with
the separate `PIN = false` suite. On each unchanged build the corrected
expectations failed exactly the three XML tests listed above.

CdxImportTest and CdxBondOrderTest brought the count to 30/30 on pin
and on the corrected combined trial, none skipped. Applying cdx-014 and
cdx-015 in either order produced byte-identical CDX2CDXML source matching
the patched combined trial. The Java 8 draft example printed an attribute
with literal `<` and bare `A]]>B` before correction. After correction
the output included `&lt;` and two adjacent CDATA sections.
