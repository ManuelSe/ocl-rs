# Clipboard byte conversions

Three suites exercise supported byte formats in headless Java. All test
records, including serialized objects, are generated locally. The adapter
is an in-memory Java class supplied through the handler's public configuration.
Its list, cached adapter and compatibility setting are restored in a finally
block. No system clipboard or native library is opened. Calls that directly
empty the operating-system clipboard, image transfers and native compatibility
with third-party applications remain outside these checks.

## Molecules and reactions

`MolecularClipboardTest` uses both configurations of a carbon center bound
to carbon-13, F and positively charged N. Checks include four atoms, three
bonds, isotope, charge, the distinct canonical identities, and maps 7 and 4
on formats that encode them. The standalone molecule SMILES and IDCode
paths omit mapping here. Both IDCode flavors test the 2D preference on
a 3D input. The achiral Sketch sample checks graph and map preservation.
The separate [Sketch record audit](sketch-records.md) covers absolute
stereochemistry in that format.

`ReactionTextTest` uses methanol with carbon-13 and atom maps 1 and 2,
oxygen in the catalyst field and a formaldehyde product. Both sides have
one carbon and one oxygen. The C–O bond order changes from one to two.
The catalyst is checked only when encoded. The standalone reaction IDCode
uses INCLUDE_DEFAULT, which omits catalysts. The RXN writer includes them
in the embedded comment. Removing that comment leaves only the MDL
participants. The test also reads both serialized reaction aliases and the
distinct Java serialized reaction SMILES flavor.

## clipboard-001

The native reader requests CF_TEXT after the richer formats. The pin
passes plain reaction SMILES to the Java object stream reader, which
issues a stream warning and returns null. A later Java string fallback
can sometimes recover this case. For a complete RXN file, an exclamation
mark in the embedded code causes the whole file to be decoded as a
reaction code. Both V2000 and V3000 examples throw an array index
exception before the fallback can run. The same files parse directly
with RXNFileParser.

The proposal recognizes the RXN header before decoding reaction codes
and parses plain SMILES directly. A null terminator is ignored. In a
separate headless adapter run, only CF_TEXT was supplied to the public
pasteReaction method. Both RXN files raised the exception on the parent.
The corrected run returned the labelled graph and catalyst from both
files and from plain SMILES. The unsuccessful plain-text case was tested
on the parent through rawToRxn alone to avoid the system fallback.

## clipboard-002

NC_CTAB and COM_MDLI_MOLFILE use one unsigned byte per line length.
The reader consumes exactly that many bytes. With UTF-8 the four
characters in café occupy five bytes, and the pin loses the entire
molecule on readback. The tests walk the independently generated
molfile and RXN records, checking lengths and bytes. The ASCII limits
are 0, 127, 128, 255 and 256. Additional names are checked when encodable
by the default charset. That charset is unchanged.

A 40-carbon alcohol to aldehyde example has a 321-byte embedded reaction
line in these runs. The original byte count wraps to 65. The proposal
declines the block when any line exceeds 255 bytes. Truncating the
comment or discarding it could lose mapping, coordinate or catalyst
information. Public raw conversion can return null. The multi-format
writers already skip null entries by source inspection. The serialized
reaction, reaction code and serialized reaction SMILES alternatives
were checked separately on the large example.

The classic writer requires one complete block. It now returns false
without invoking the adapter for an oversized reaction. Applications
using this route alone must handle failure. Small valid reactions still
reach the fake adapter. Serialized molecule and reaction paste commands
also ran through that adapter with valid first-choice data. Desktop
fallback behavior remains unverified.

## Verification

- `Evidence` resolved 58 distinct signatures in 13 parameterless tests,
  including 22 ClipboardHandler signatures. `Challenge` passed all 13
  with assertions enabled on pin 8b796f0e twice, release fca222ea,
  parent 4a80692d and union29 on c67b5174. PIN branches capture Java
  observations. Six corrected expectations failed on the original parent.
- Both proposals applied with zero fuzz and compiled via
  `javac --release 8`. Four text checks and five framing checks passed
  on their respective isolated builds, and all 13 passed jointly on each
  of the four baselines. Both example programs were checked unchanged,
  individually corrected and jointly corrected on each.
- The combined pin passed 217 previous tests selected by
  `(Reaction.*|.*Clipboard.*|Cdx.*|Sketch.*|Molfile.*|.*Transfer.*|.*View.*|WMFExport)Test`.
  The two proposals await independent review.
