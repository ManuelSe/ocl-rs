# High bond orders in CDX and CDXML

[CdxBondOrderTest](../validation/java/src/test/java/CdxBondOrderTest.java)
tests order four and five between transition metals. The Java molecular
model added these orders in 73d1cc70. The [CDX order table](https://chemapps.stolaf.edu/iupac/cdx/sdk/properties/Bond_Order.htm)
assigns 8 and 16. The value 65535 leaves order unspecified.

* cdx-003 checks the writer independently. It reads the terminal bond
  object's three properties by key, verifying lengths and terminators.
  The output for both high orders is 65535. The two extra switch cases
  leave the existing mappings for orders one to three unchanged.
* cdx-004 uses handwritten CDXML and a separately constructed binary
  document. CDX2CDXML recognizes both codes. CDXParser falls through
  to the metal–ligand case for both strings, yielding order zero.
  The reader proposal handles the two exact orders and retains the
  legacy fallback for 4.5 and 5.5, which would otherwise be truncated
  before dispatch. The handling of unsupported orders remains a
  compatibility observation. No new policy for fractional bonds is implied.

For each of the pin, 2026.12.2 and 4a80692d, both the observed and
corrected suites were run on unchanged code, the two single corrections
and the pair. All 24 runs matched the predicted pass and failure sets.
The examples were also compiled as Java 8. A separate round trip on these
three corrected builds and the combined proposal build retained both
elements, atom and bond counts and bond order across 180 cases per build.
Use every ordered pair of Cr, Mo and W, five bond orders and endpoints
at (0,0) and (±1,±1). This checks representation only. No particular
metal complex, oxidation state or stability is assumed.
