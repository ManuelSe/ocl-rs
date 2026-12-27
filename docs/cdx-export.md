# CDX clipboard output

[CdxExportTest](../validation/java/src/test/java/CdxExportTest.java) sends
synthetic molecules and reactions through both ChemDrawCDX buffer methods
called by ClipboardHandler. The test reads the byte stream directly,
including the signature, object tags, lengths and terminators. It follows
bond endpoints and the lists of reactant and product fragment IDs. It
allows property order and absolute object IDs to vary. The public inner
CDXReactionStep class exercises inherited methods on its private base.

## Drawing coordinates

For cdx-001, consider a bond from (0,0) to (1,1). The writer subtracts
the lower corner, scales to fit the larger dimension, and adds 1,048,576
to both integer coordinates. The molecule target extent is 10,485,760.
Translating the drawing by (0,10) leaves the expected second position
at (11,534,336, 11,534,336). The pin writes (−116,508, −116,508).
The height expression uses maximum X minus minimum Y, giving −9.
For a vertical line through the origin the zero denominator also produces
a saturated integer before the offset is added.

The same expression is used for reactions. The reaction maxima start
at the smallest positive double. A drawing spanning −8 to −4 on both
axes therefore fills half of its expected 16,777,216 units even with
equal X and Y ranges. The proposal fixes both ranges, handles zero
extent, and keeps double precision until the integer conversion. The
latter can change low coordinate bits. Physical dimensions and fonts
in external consumers remain untested.

## Chemical properties

For cdx-002, the [node table](https://iupac.github.io/IUPAC-FAIRSpec/cdx_sdk/Node.htm)
and the individual property definitions give independent checks.

| Property | Tag | Payload |
| --- | --- | --- |
| [Isotope](https://chemapps.stolaf.edu/iupac/cdx/sdk/properties/Atom_Isotope.htm) | 0x0420 | Signed two-byte mass number |
| [Charge](https://chemapps.stolaf.edu/iupac/cdx/sdk/properties/Atom_Charge.htm) | 0x0421 | Signed byte |
| [Radical](https://chemapps.stolaf.edu/iupac/cdx/sdk/properties/Atom_Radical.htm) | 0x0422 | Singlet 1, doublet 2, triplet 3 |

The stereo guard drops all three properties on ordinary atoms. The OCL
radical flags also require a four-bit shift. A single modified carbon
must avoid the fixed CH4 text object because an explicit label takes
precedence. Plain methane and a labelled tetrahedral centre are controls.

## Verification

In each of 2026.12.1, 2026.12.2 and 4a80692d, run the six methods twice,
once with pinned observations and once with the independent corrections.
Each isolated change flips just its own test. Together both corrections
pass all six corrected checks. The short examples scan for known field
headers in their specific fixtures. Only the full tests use the structured
reader. No clipboard access or ChemDraw installation is required. Rendering,
large object counts and long property records are outside this panel.

A second reader checked synthetic offsets and axes. For 940 two-atom
drawings the number of errors exceeding one integer unit fell from 886
to zero. In 960 reaction drawings the count fell from 885 to zero.
Coincident bonded atoms can acquire new positions during helper preparation.
The scale rule applies to the bounds after that step. Across 240 combinations
of node properties, including 60 neutral radicals, the number of discrepancies
fell from 230 to zero. Applying either change in isolation preserved the
other panel's original counts. The combinations exercise serialization
and do not all represent stable chemical species.
