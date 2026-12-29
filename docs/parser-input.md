# Local parser inputs and record boundaries

[ParserInputTest](../validation/java/src/test/java/ParserInputTest.java)
covers the four public static methods of
[ParserUtils](../upstream/openchemlib/src/main/java/com/actelion/research/chem/io/ParserUtils.java).
All external inputs are synthetic files in a private temporary directory,
memory streams or a bundled resource. No network service or clipboard is
used. The name resolver runs in an isolated test class and is restored
in a finally block.

## parserutils-001 · literalFilename

[CDXParser.parseFile(String path)](../upstream/openchemlib/src/main/java/com/actelion/research/chem/io/CDXParser.java#L86)
passes the path to the byte loader. Its URL helper explicitly adds a file
prefix for ordinary paths. The earlier [CDX input checks](cdxml-import.md)
also pass a path string. No upstream application caller or explicit
escaping contract was found. The proposed interpretation is that an
absolute filesystem path denotes the literal file. This assumption is
the main uncertainty for review.

Two CDXML drawings each have one single bond, a methyl group, and no
formal charge. Methanol has one oxygen with one implicit H. Methylamine
has one nitrogen with two implicit H. Check the atoms, H counts, charge
and edge directly.

- Store methanol as `sample.cdxml` and methylamine as
  `sample.cdxml#2.cdxml`. The absolute path of the second file returns
  methanol. Deleting the second file still returns methanol. A literal
  filename `sample%2Ecdxml` also returns the wrong graph.
- Both escaped file URIs select the correct drawing. An explicit URL
  fragment continues to select the underlying file. The `localFiles`
  controls also check spaces, ordinary missing files, the exact bytes
  and text decoding with the current default charset.
- The proposed change uses File.toURI only on absolute filesystem paths.
  Explicit URLs and relative paths retain the existing logic. Relative
  path policy, other platforms and remote protocols are outside scope.

## parserutils-002 · outputLimit

Copying 1,025 bytes from a 2,048-byte input to an output stream consumes
the entire input on the pin. A short-read stream illustrates the same
failure below the internal 1,024-byte buffer size. Two 152-byte CDXML
drawings are concatenated with no separator. With reads capped at 83
bytes, the first request copies 166 bytes, consuming the first 14 bytes
of the next document. The corrected copy leaves 152 bytes and the two
separate records parse as methylamine and methanol in that order.

The pin reduces the next read length only when the bytes are collected
in an array. The proposal applies the remaining allowance before
either destination is used. Compare both the exact output and unread
suffix of a deterministic 5,213-byte sequence at seven positive limits
and five chunk sizes. The custom stream reports zero available bytes
even before the first read.

`streamControls` also checks 55 array-return combinations, including
unlimited, zero-length, exact-length and early EOF. Another 24 cases
exercise the independent close flags on aligned, short, unlimited
and empty copies. The output path returns null. The repository callers
request unlimited reads into arrays. No production bounded output
caller was found. Exception-time ownership and copies beyond the range
of an integer byte counter remain untested.

## Other controls

- `resource` compares the full bundled bond-length resource with a JDK
  stream read and verifies the declared data row count. This checks
  delivery, without drawing conclusions about the numerical parameters.
- `localNames` checks a resolver hit, miss and local-first hit through
  the two public dispatch paths. Both fallback methods fail the test
  if called. The earlier [name checks](drawing-syntax.md) cover
  alternate and batch dispatch with test doubles.

## Focused checks

Compile the test with the OCL JAR and JUnit standalone. Run
`java -ea -jar junit.jar execute -cp classes:ocl.jar -c ParserInputTest`.
The proposed expectations use a temporary copy with `PIN = false`.

| Build | Characterization | Proposed assertions |
| --- | --- | --- |
| Pin 8b796f0e | 6/6 twice | 4/6 |
| Comparison 4a80692d | 6/6 | 4/6 |
| Combined 7621a47a | 6/6 | 4/6 |
| Comparison plus each change separately | — | 5/6 each |
| Comparison plus both in either order | — | 6/6 each |
| Pin or combined build plus both | — | 6/6 each |

The two patch orders produce identical source. Both Java 8 examples
were run on all nine comparison configurations. Only the path change
alters the two returned atomic numbers, from 8 and 7 to 7 and 7. Only
the limit change alters the written and remaining counts, from 2,048
and 0 to 1,025 and 1,023. With CdxImportTest and DrawingSyntaxTest,
the pin and the corrected combined build each passed 32/32 tests with
their respective assertions and no skips.
