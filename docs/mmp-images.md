# MMP transformation images and Base64 streams

## mmp-015

[The JSON image helper](../upstream/openchemlib/src/main/java/com/actelion/research/chem/mmp/MMPReader.java#L1862)
writes a PNG into OCL's Base64 output stream and reads the destination before
the encoder has finished. The encoder holds one or two pending bytes until
[`flushBase64()` or `close()`](../upstream/openchemlib/src/main/java/com/actelion/research/util/Base64.java#L2002).
The JSON and Base64 remain readable. The PNG loses part of its
[final checksum](https://www.w3.org/TR/png-3/#11IEND).
An empty IEND chunk ends with CRC32(`IEND`) = `ae426082`. A viewer can
show the whole diagram even when this checksum is incomplete.

The proposed change closes the encoder before reading the UTF-8 string.
[The regression](../validation/java/src/test/java/MmpPngTest.java) uses
JDK ImageIO and the JDK Base64 encoder as independent transport checks.
Images are selected by the actual PNG length modulo three, so individual
fonts and compression settings need no stored pixel expectations. The
private helper is invoked directly for synthetic images. Public JSON
exports separately check the PNG signature, width and trailer.

On OpenJDK 21.0.10 in headless mode, a one-pixel transparent ARGB image
required 68 PNG bytes. The pin returned 66 bytes. The proposal returned
68. Seven public exports used a butan-1-ol seed and substituted the
terminal OH group. These byte counts are local observations.

| Replacement | Original | Proposed | Bytes missing |
| --- | ---: | ---: | ---: |
| Cl | 2841 | 2842 | 1 |
| Br | 2841 | 2842 | 1 |
| NH₂ | 2931 | 2931 | 0 |
| F | 2469 | 2470 | 1 |
| SH | 2931 | 2932 | 1 |
| I | 2577 | 2577 | 0 |
| CH₃ | 2331 | 2333 | 2 |

Each original buffer matched the exact prefix ending on a three-byte
boundary. Every corrected chunk passed CRC verification and every
non-image JSON field was preserved. A separate local comparison used
three image types (ARGB, RGB, grayscale), widths 1–48, height 17 and both
flat and seeded random pixels. The 288 inputs included 88 aligned, 123
one-byte and 77 two-byte remainders. All aligned outputs matched
before and after. All 200 partial outputs were truncated on the original
and all 288 proposals matched the complete JDK encoding.

These observations reproduced on `8b796f0e`, `4a80692d`, `46b34fc3` and
combined baseline `5ed037f82`, each with and without the isolated edit.
Only `MmpPngTest.completeImages` changed outcome when the corrected
expectation was substituted. The aligned control passed in both modes.
No claim is made about rendering quality or downstream viewer behavior.

## Base64 support component

[Base64TransportTest](../validation/java/src/test/java/Base64TransportTest.java)
checks array slices, read-only and direct buffers, whitespace, standard,
URL and ordered alphabets, wrapping, gzip, trusted in-memory objects,
temporary files and stream boundaries. Separate controls exercise
invalid ranges, invalid characters, incomplete groups and nulls.
The JDK encoder and decoder, literal vectors and manually chosen
six-bit indices supply independent expectations. Closing a partial
group is checked after suspension, a literal separator, resumption
and repeated explicit flushes. A mutation omitting the close-time
flush failed that final assertion.

All nine tests passed twice on the pin. The focused JaCoCo capture
entered all 42 bytecode methods, 396 of 449 lines and 171 of 196
branch outcomes. Test bytecode directly calls 34 of 35 public
signatures. The anonymous class resolver is entered indirectly
through the class-loader overload. These measurements apply to the
four Base64 class files alone. They do not establish universal
malformed-input handling or validate untrusted deserialization.
