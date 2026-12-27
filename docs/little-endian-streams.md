# Little-endian binary streams

[LittleEndianStreamTest](../validation/java/src/test/java/LittleEndianStreamTest.java)
uses synthetic byte sequences. The pin is OpenChemLib 2026.12.1
(`8b796f0e9e24d0e216baf42419806ed62f863ccf`). Run
`python3 scripts/project.py test-java` after inventory integration.
The 14 tests exercise all public constructors and methods in
[LittleEndianDataInputStream](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/util/LittleEndianDataInputStream.java)
and [LittleEndianDataOutputStream](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/util/LittleEndianDataOutputStream.java).
Sketch reads and writes binary records through these classes. ChemDrawCDX also
uses the writer. No chemistry resources or molecule fixtures are needed here.

## Independent byte expectations

- A hand-encoded record tests field order, truncation of oversized arguments,
  the sign bit at each width, an unpaired UTF-16 code unit and two exact
  floating-point values. The input is built independently of the output.
- Compare all 256 byte and 65,536 word patterns with little-endian JDK
  ByteBuffer encodings. Check signed, unsigned, boolean and character
  interpretations. Exercise 4,096 int/long pairs including each one-bit
  pattern, each complement and reproducible additional values.
- Compare raw IEEE 754 bits for signed zero, subnormal and normal boundaries,
  maximum finite values, infinities and signed quiet NaNs. A read preserves
  the quiet payload. A write canonicalizes it under the DataOutput rules.
  Signaling NaNs are outside this check.
- Distinguish the low octet of each code unit, little-endian UTF-16 and
  Java modified UTF-8. The instance UTF methods use a big-endian length.
  The static readUTF(DataInput) obtains its length through the supplied
  reader, so a little-endian reader needs the length in the opposite order.
  The two forms are tested separately. Include NUL, a surrogate pair, empty
  text, malformed and truncated sequences, and 65,535 versus 65,536 encoded
  bytes. No change to the wire format is proposed.
- Truncate each fixed-width field at every possible short length. Check
  partial buffer updates, one-byte source reads, offset sentinels, skip
  limits, propagated I/O failures, byte counts, flush and close forwarding.
  The suite makes no thread-safety or arbitrary underlying stream guarantees.

## Two compatibility discrepancies

### endian-001 · Negative readFully length

`negativeLength` observes the pin returning normally and printing a
diagnostic for −1 and Integer.MIN_VALUE. The input position and destination
remain unchanged. The DataInput range contract calls for an
IndexOutOfBoundsException. Forwarding the call to DataInputStream performs
that check. `sliceBoundaries` covers legal zero lengths, invalid offsets,
oversized lengths and valid reads. Sketch computes several lengths from
signed record fields. Invalid negative requests that previously continued
would now fail. No claim is made about recovery from malformed Sketch files.

### endian-002 · Mixed reads after a carriage return

`afterCarriageReturn` reads the bytes A, CR, B, C with the deprecated
readLine, a one-byte bulk read and a typed byte read. The pin returns
A, C, B. A single byte after CR can also be hidden by premature EOF.
The JDK line reader saves a non-LF lookahead byte. The raw read bypasses
that buffer. Using the same DataInputStream for bulk reads restores A, B, C
and the last byte at EOF. `lineTerminators` checks LF, CRLF, a terminal CR,
repeated lines and a typed read following CR. This preserves the deprecated
method's byte-oriented interpretation.

## Verification

On the pin, focused JaCoCo 0.8.13 execution covered 19/19 methods,
33/33 lines and 2/2 branches in the reader, and 18/18 methods, 55/55
lines and 2/2 branches in the writer. In a disposable source copy,
reversing the two low bytes on integer reads and retaining float NaN
payloads on write caused six test failures.

The two Java files have identical contents on the pin, 2026.12.2
(`fca222ea`) and the snapshot (`4a80692d`). Both example programs were
compiled from the draft text and run on those three baselines and their
isolated patched classpaths. Each correction changes just its own
witness. With the two corrected expectations, both patch orders produce
identical source and pass all 14 tests. The tracked tests retain the pin's
observed behavior. Neither discrepancy has been accepted as a reference
exception.

An additional local comparison used JDK 21 DataInputStream on matching
ByteArrayInputStream instances. The following sweep was run outside the
14-test suite on each of the three versions.

- For every byte after A and CR, append zero, one or two bytes from O, P.
  Read the line, then request one through four bytes at offset one in a
  six-byte array. Compare the returned count and destination. The original
  disagreed in 3,058 of 3,072 cases. LF terminates the line and two more
  one-byte reads have identical adjacent bytes. With endian-002 there
  were zero differences.
- Cross source and destination lengths from zero through five with both
  offset and length chosen from −1 through 6 plus the signed int limits.
  Compare exception class, destination bytes and remaining input.
  All 720 negative lengths among 3,600 requests differed on the original.
  With endian-001 there were zero differences. Neither isolated change
  altered the results of the other sweep.
