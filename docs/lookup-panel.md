# Descriptor encodings and lookup tables

Run `python3 scripts/project.py test-java` after setup on 8b796f0e.
These synthetic cases check exact compatibility. They contain no
external compound data.

## Six-bit encoding

[CodecPanelTest](../validation/java/src/test/java/CodecPanelTest.java)
constructs a textual bit stream, pads on the right to a multiple of six
and indexes the format alphabet. Replace zero and maximum runs in
descending length order from 14 to 2. No replacement symbol belongs to
the data alphabet. This provides an independent implementation of the
wire layout in
[DescriptorEncoder](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/DescriptorEncoder.java).
Check bytes before decoding to avoid two compatible packing errors
concealing each other.

- Six constant counts including 0 and 63 at lengths 1–64 yield 384 cases.
  Cycle through signed extrema, 0, −1 and a mixed word in 64 fingerprints.
  Pack each adjacent pair as high then low for the 32 even lengths.
- For 65 array sizes use Java Random seed 12891 with a mix of zero,
  powers of two, lower-bit masks and nonnegative values. Check the
  sign-reservation bit, size width, size, width of the per-value widths,
  and every width and value. Reuse the encoder on ragged arrays.
- Combine all ID widths 0–15 with positive count widths 1–15. The
  uncompressed pair header contains three bits for trailing padding
  followed by two four-bit widths. Compare all 240 byte strings and
  both decoder overloads. Keep an empty descriptor separate from
  the single zero-count failure marker used by
  [DescriptorHandlerFunctionalGroups](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/DescriptorHandlerFunctionalGroups.java).

The tests cover valid records and selected sentinels. Zero-length
binary fingerprints are treated as failures by their handlers. This
panel does not define new encodings for them, negative counts or
arbitrary malformed input. See [concurrent initialization](publication-audit.md)
for the separate first-use problem.

## Isotopes and ordered annotations

[LookupPanelTest](../validation/java/src/test/java/LookupPanelTest.java)
reads the 109 element blocks in the pinned
[IsotopeHelper source](../upstream/openchemlib/src/main/java/com/actelion/research/chem/IsotopeHelper.java).
Require the element comments to be consecutive and all 2,922 rows to
map in increasing mass-number order. Compute mass number as proton
count plus neutron count. Match the source decimals exactly against
the JAR. Verify that the neutral masses round to the corresponding
mass numbers, carbon-12 has mass 12 and missing lookups on either
side of each block return NaN. Mutating a returned list must leave
future calls unchanged.

The percentage field is relative to a peak of 100. For example,
carbon-12 is 100 even though carbon-13 is positive. Never use it as
a normalized fraction without conversion. Agreement with the table
does not certify modern mass values. See [formula checks](formula-audit.md).

The metadata list test checks append order, duplicate entries, Unicode,
null, empty strings, type tags and bounds failures. Contents are opaque
strings to this container, including the illustrative IDCode field.

## Additional independent checks

For each of the 65 sizes, pack two ragged matrices independently.
The five-bit count width must accommodate both the row count and
the longest row. The next five bits encode the width required by the
largest value. Then write the row count and each row length followed
by its values. For rows [1] and [] the bits are
`00010 00001 10 01 1 00` before padding, giving `46N`. An empty outer
array gives ten zero bits, padded to twelve and compressed to `!`.

Across the isotope blocks, 83 peak at exactly 100 and the other 26
contain only zeros. Both carbon lookups at mass number 999 return NaN.
The three declared tags for IDCode, text and double have values 1, 2
and 3. The pin also stores 4 and −1 unchanged as opaque integers.
