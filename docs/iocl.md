# File and stream support

[IOCLTest](../validation/java/src/test/java/IOCLTest.java) uses JUnit
temporary directories and in-memory streams. `FractalDimensionMoleculeMain`
reads SMILES records via `IOCL.readLines2List(File)`. `MatrixTests` uses
the path-based append overload. Their record order and append behaviour
are covered. Neither caller uses the methods proposed for correction.

## Contracts and controls

- Every byte value is exercised, including zero and 255. Files are
  overwritten at lengths 0, 1, 511, 512, 513, 8193 and 0. Expected bytes
  come from an arithmetic sequence. Independent JDK reads check both
  copies. A simulated full sink checks propagation of the original error.
- Line lists preserve blank records. Whole-file reads normalize line
  endings. `readLine(Reader)` retains CR while `readLine(InputStream)`
  removes it. Channel offsets are checked across two full 1000-byte
  blocks and an unterminated record. Tag extraction and
  `StringReadChannel` are checked with UTF-8 and short reads.
- The two-argument path writer appends by default and the File overload
  replaces. Numeric records are compared with literal text, including
  negative zero. The serialization check uses only the locally written
  string CCO and its literal Java stream header, type, length and bytes.
- Directory tests check containment and uniqueness without predicting a
  date or modifying the user's home. Home-directory helpers, stack dumps
  and standard output are excluded. No permissions, directory ordering
  or platform-specific file separator is assumed.

## iocl-001 · borrowed inputs and multibyte text

1. `borrowedInputs` checks both `redirect` overloads and
   `copy(InputStream, File)`. All three explicitly promise that the
   input stays open. All three close it on success. The proposed change
   removes the two closes in redirect. File-to-file copy still closes
   both streams it opens. Clients relying on implicit closure must
   explicitly close their own streams.
2. `streamBoundary` places é at offsets 510 through 513 after ASCII
   text. Its UTF-8 bytes C3 A9 straddle the block at offset 511.
   Decoding each block independently gives two replacement characters.
   A seven-byte short read reproduces this with only six preceding
   characters. A single reader retains decoder state between reads.
3. `channelEncoding` checks a one-character string whose UTF-8 encoding
   takes two bytes. A one-byte buffer overflows. The proposal wraps the
   encoded bytes, continues after a short write and reports zero progress
   as an IOException. Regular file channels were tested. Forced short or
   stalled writes were not simulated.

The default charset is preserved. ISO-8859-1 encodes é as one byte,
so only the ownership issue is expected there. No changes to unrelated
line readers or assumptions about scientific outputs are proposed.

## Focused verification

JUnit Console with assertions enabled and `-c IOCLTest` passed 15/15
on each of pin `8b796f0e`, comparison `4a80692d` and the combined trial
`ec94cac2`, both before and after applying the Java 8-compatible patch.
Each was exercised with JVM defaults UTF-8 and ISO-8859-1. The tracked
tests capture observations with `PIN = true`. The separate correction
suite sets it to false. Against each uncorrected UTF-8 build exactly the
three tests above failed under correction expectations. With
StringTextTest and FractalDimensionTest, 32/32 passed on pin and on
the patched combined trial, none skipped.

The draft example was compiled with Java 8 targeting. Its three output
lines on each UTF-8 baseline were `closed`, `false`, `overflow`. After
the change they were `-1`, `true`, `513`. With ISO-8859-1 only the
first line changed, the others were `true` and `512`.
