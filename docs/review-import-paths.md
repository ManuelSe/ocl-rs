# Review of RDfile boundaries and local drawing inputs

[ReviewImportPaths](../validation/differential/ReviewImportPaths.java)
uses two local Open Babel outputs and OCL's MOL and RXN writers.
All data are synthetic. Compare the existing
[RDfile checks](rd-isotopes.md) and [local input checks](parser-input.md).
This is additional evidence for review. It does not grant approval.

## Recommendation

- **rdfile-group-001 merits a PR.** Silent reassignment of a sample
  label occurs in homogeneous files. The S3 impact is supported.
  The group's former D confidence comes from rdfile-007, a separate
  error-handling question. Recommend B for that part and C for the
  aggregate under the lowest-member rule. Mixed lists remain C. If the
  scope is narrowed, the homogeneous identifier and field-loss cases
  stand on their own. No split is necessary to demonstrate them.
- **parserutils-group-001 merits a PR at S3-B.** An existing drawing
  with the wrong chemistry is returned silently. A plain absolute path
  argument is plausible and the name of the public entry point supports
  it. The exact escaping convention is undocumented. The independent
  byte-copy fix has a clear boundary contract but limited known exposure.
  Both changes can stay together. Retain the distinction in the PR text.

## RDfile

OCL's MolfileCreator, MolfileV3Creator, RXNFileCreator and RXNFileV3Creator
supply complete embedded blocks. The local tools provided no full RDfile
writer. The outer version 1 framing, fields and registry references
are constructed in the probe, using the grammar cited in the earlier
RDfile checks. Each reader receives UTF-8 text with a five-character
buffer. The two samples are methanol and ethanol. For reactions check
the corresponding aldehyde as product. The connected C/O skeleton,
atom count and C–O order distinguish both the substrate and product.

Run each case for both formats and both record classes.

- A bare reaction header works throughout. Both bare molecule headers
  throw before the embedded molecule is parsed on the parent.
- A two-line field and a continued line ending in column-81 plus must
  give a newline in the first case and a joined value in the second.
  A homogeneous two-record CRLF file checks inline IDs, counts before
  and after EOF, and the absence of leftover fields.
- A registry-only record between two embedded entries supplies its own
  Sample field. The parent returns the first molecule or reaction with
  the value **reference** instead of **lot-1** and counts only two of
  three records. Separate schema discovery starting at a registry-only
  record also misses fields. This loss needs no mixed file assumption.
- Alternating an embedded reaction and molecule assigns lot-2 to the
  first entry. Both readers have lookahead and field discovery dispatches
  on each record's type. But their Javadocs describe lists of molecules
  or lists of reactions. Stop at either tag is a defensible policy.
  Whether mixed lists are officially supported remains uncertain.

GenericEditorArea uses isReactionNext followed by getNextReaction
to load a reaction. It does not consume this probe's Sample field.
The demonstrated metadata loss affects parser clients that read fields.
The test does not establish that a GUI displayed the wrong identifier.

A local GZIPOutputStream produces the final two inputs. A complete
compressed reaction loads. Limiting input to the ten-byte gzip header
and one byte of compressed data produces a genuine read error during
initialization. The parent advertises a record and then throws a null
pointer exception. The header patch prevents that sequence and matches
the unavailable-file constructor convention. The choice to signal no
available records instead of exposing an I/O error is still a policy
decision. It cannot distinguish an interrupted header from an empty
input. No general retry or recovery claim is made.

## Drawing names and byte boundaries

Open Babel 3.1.1 produced 1,332-byte CDXML files for straight chains of
18 carbons terminated by O or N. Check the terminal atom and implicit
hydrogens, 18 single bonds, zero charges and chain degrees. The files
have identical length. No OS clipboard, remote service or user data
are involved. OCL disables external DTD loading and the reproduction
also denies external DTD access through JAXP.

The parent resolves the literal path of lot.cdxml#2.cdxml to lot.cdxml,
and lot%202.cdxml to lot 2.cdxml. Both requests return the alcohol in
place of the amine. The first wrongly resolves even after the requested
file is removed. The patch preserves literal path characters. Explicit
file URLs produced by Path.toUri() select the correct drawing before
and after the change, including an intentional fragment. Ordinary names
and spaces pass throughout. A caller that supplies an already escaped
path without a URL scheme may experience the opposite change. The
single-slash file URI from File.toURI() was unavailable on all tested
builds. That observation is separate from the scored cases.
No application caller specifying the escaping policy was found.

A regular FileInputStream over the two drawings in succession tests
the public copy API. The first bounded output request writes 2,048
bytes instead of 1,332 and leaves only 616 bytes. The fix returns
the complete second drawing as the unread suffix. Array destination
and unlimited-copy controls are unchanged. This is a byte boundary
test with no claim that concatenated XML is a valid single document.
The known OCL callers read unlimited arrays.

## Verification

| Build | RD / 30 | Drawing and copy / 13 |
| --- | ---: | ---: |
| Pin 8b796f0e twice and parent 4a80692d | 3 | 9 |
| Mixed record boundary only f19c2af7 | 7 | 9 |
| Header I/O only a76e7a6a | 4 | 9 |
| Literal paths only 0b8de88d | 3 | 12 |
| Bounded output only 4eaebd65 | 3 | 10 |
| RD group 4efc14fe | 30 | 9 |
| ParserUtils group cf594c83 | 3 | 13 |
| Both groups together and integrated d7b712ed | 30 | 13 |

No skipped checks. Each case reports the first failing condition and
the probe continues to the next case. No discrepancy appeared between
the two groups applied together and the integrated reader changes.

Use JDK 21 and the local obabel executable. Set OCL to the desired local
JAR. For isolated checks prepend the class output directory after
compiling the changed class with javac --release 8 against the parent.
The probe uses temporary files, reports test status on stderr and exits
nonzero if any check fails. The original CDXML files remain in the
scratch directory for inspection.

```sh
out=$(mktemp -d)
obabel -:"CCCCCCCCCCCCCCCCCCO" -ocdxml --gen2D > "$out/alcohol.cdxml"
obabel -:"CCCCCCCCCCCCCCCCCCN" -ocdxml --gen2D > "$out/amine.cdxml"
javac -proc:none -cp "$OCL" -d "$out" validation/differential/ReviewImportPaths.java
java -ea -Xmx128m -XX:ActiveProcessorCount=2 -Djava.awt.headless=true \
  -Djavax.xml.accessExternalDTD= -cp "$out:$OCL" ReviewImportPaths \
  "$out/alcohol.cdxml" "$out/amine.cdxml"
```
