# Binary payloads in text records

[BinaryCodecTest](../validation/java/src/test/java/BinaryCodecTest.java)
checks
[BinaryEncoder](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/util/BinaryEncoder.java)
and
[BinaryDecoder](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/util/BinaryDecoder.java).
[DWAR detail extraction](dwar-entry.md) consumes this encoding.
Run `python3 scripts/project.py test-java` after suite integration.

## Independent representation

Write a 32-bit item count and the requested number of bits per value
as one sequence of binary digits, most significant first. Right pad the
last partial group with zero bits. Convert each group to a character
by adding its unsigned value to the alphabet base. Compare text before
decoding. Pass independently constructed text to the reader. The
default grouping uses six bits per symbol from character 64, with a
platform line terminator after 80 symbols or the last partial line.

A count of one and byte 42 give five zero symbols, then binary 010010
and 101000. Thus `@@@@@Rh` yields one byte and leaves any following
character unread. Empty arrays give six zero symbols. Check all byte
patterns, lengths near 80 symbols, tabs and CRLF, writer flush and
ownership, and propagation of explicit I/O failures. Seed 75 covers
widths 1–32 with nonnegative values across six symbol widths and five
wrapping settings, including disabled wrapping. Full-width negative
words are checked separately.

## Pending findings

The tracked test uses `PIN` for Java observations. A separate copy
checks proposed corrections. Neither direction uses the other codec
to generate the expected representation.

* **binarydecoder-001** (`truncated`). The decoder treats the end of
  input as a separator and retries indefinitely. The in-suite reader
  traps a second EOF read on every short prefix of the byte-42 example.
  Check for EOF before subtracting the base and throw EOFException.
  This follows the existing IOException path in the convenience methods,
  which return null. Separate processes confirmed nontermination on
  empty and short input within a 700 ms observation window after JVM
  startup. The repeated-read test establishes the loop independently
  of timing.
* **binaryencoder-001** (`signedWord`). A signed shift in the high
  part of a 32-bit word can overwrite a partially packed symbol.
  For one value of −1, the sixth symbol should carry bits 01 1111
  and have character code 95. The pin writes 63, below the alphabet
  base. Use an unsigned shift. Existing corrupted outputs cannot in
  general be recovered. Byte and smaller positive inputs are unchanged.

## Evidence

Six tests ran with original and corrected expectations against the pin
`8b796f0e`, release 2026.12.2 and snapshot `4a80692d`. Exact differences
on original, isolated and combined builds were zero, one and two
for original expectations and two, one and zero for proposed ones.
Reverse application gave identical sources. Both draft examples were
run before, individually and together on all three versions.

Seed 7501 provided 480 more arrays of length 0–39 with arbitrary signed
words and group widths 1–12. The pin differed from independently packed
text on 457 arrays. Applying the encoder change alone or together with
the decoder change removed all 457 differences. Independent decoding
passed throughout. The combined codec changes passed all 23 DWAR tests
with both the original and corrected DWAR implementations on the pin.
Focused JaCoCo covered all 60 encoder lines and 24 branches and 40/44
decoder lines with all 14 branches.

Scope is valid widths, ordinary alphabet offsets, complete values and
premature EOF. Invalid alphabet configuration, malicious size headers
and allocation limits remain outside this unit.
Branch-local `python3 scripts/project.py verify` passed with 653 tests
and 119 prior differences before central registration. Rust remains
blocked.
