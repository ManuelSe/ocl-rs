# PDB section cursors, residue lookup and mmCIF filenames

The three suites use synthetic local input. They supplement the
[PDB entry](pdb-entry.md), [assembly](pdb-audit.md) and
[mmCIF entry](mmcif-entry.md) checks. Reference pin `8b796f0e` is
unchanged. The two locale differences await independent review.

## Record boundaries

`PdbSectionTest` sends the same 80-column records to the individual
section readers and to `PDBFileParser.parse(BufferedReader)`. A test-only
`SectionAccess` bridge in the parser package calls the package-private
parse methods. Constructors, public result maps and cursors are called
directly from the test. Expected entries are literal transcriptions
independent of both parsing paths.

| Section | Zero-based input range | First unread row | Controls |
| --- | --- | ---: | --- |
| HETNAM | 1–3 | 4 | ATP continuation, short nickel identifier and reuse at end of input |
| HETSYN | 4–6 | 7 | Synonym delimiter, continuation and change of identifier |
| FORMUL | 7–10 | 11 | Continuation, ion and water marker outside the formula text |
| SITE | 11–13 | 14 | Five members over two lines, negative sequence number, insertion code and site change |

Padded three-column identifiers are retained as map keys. The nickel
record has key `" NI"` whereas its coordinate record has residue name
`"NI"`. This is an observed representation distinction. There is no
automatic join in this path. A wrong initial tag is rejected. A second
parse replaces the map without changing the previously returned map.

The standalone `RemarkParser` case checks numbers 1, 2, 3 and 800,
whitespace normalization, stopping at SEQRES and clearing the result
on reuse. The production PDB reader skips general REMARK parsing and
extracts resolution separately. It returns the literal value 1.90 in
the synthetic entry. The standalone check does not imply support for
general remark extraction from entries. The `MMCIFElement` check uses
a minimal concrete subclass, consumes a quoted value and delimiter,
then reinitializes the same cursor for a second block.

## pdb-019 · ASCII residue codes

`PdbResidueLocaleTest` constructs two carbon ATOM records with serials
111 and 112, chain X, author sequence −12 and insertion code B. The TER
marker sets the terminal flag on addition of the second atom. The test
checks sequence, atom names, chain, residue name and the signed Cartesian
coordinates in Å, including the established PDB Y and Z inversion.

A Cα–Cβ single bond exists in isoleucine, histidine, alanine and serine.
The two atoms are placed 1.53 Å apart and then deliberately stretched
to 2.40 Å to distinguish template assignment from distance perception.
Only the first distance represents ordinary geometry. The test exercises
both `AminoAcids.createResidue` overloads and the `Residue(true, true,
false, ...)` path used by the assembler. The map uses atom names as keys.

With a Turkish or Azerbaijani default, ASCII uppercase I is lowercased
to dotless ı. The keys `ile` and `his` are missed, both creation overloads
return null, and `Residue.build()` falls back to geometry. This gives a
single bond at the ordinary distance and none at 2.40 Å. The corresponding
lowercase codes retain the template bond at both distances. Alanine and
serine are unaffected. An unknown code continues to yield null.

The separate correction uses `Locale.ROOT` for the template key. All four
codes then retain the expected single bond through both creation overloads
and the builder. The stretched control demonstrates a possible consequence,
without estimating its frequency in archived structures.

## mmcif-008 · Compression by suffix

`MmcifSuffixTest` writes one gzip stream with a literal `_entry.id TEST`
and copies its bytes under different filenames. Equal bytes are checked
before reading via the File and String overloads. A plain `.CIF` file
contains the same uncompressed text.

| Suffix | Pin under English or German | Pin under Turkish or Azerbaijani | Corrected |
| --- | --- | --- | --- |
| `.CIF.GZ`, `.MMCIF.GZ`, `.cIf.gz` | TEST | null | TEST |
| `.cif.gz`, `.mmcif.gz`, `.cif.GZ`, plain `.CIF` | TEST | TEST | TEST |

The file overload lowercases the filename before comparing both gzip
suffixes. A dotless ı prevents either comparison from matching and the
compressed bytes are opened as plain text. The correction computes the
lowercase name once with `Locale.ROOT`. The suffix still determines
compression. A mislabeled plain file may consequently fail gzip decoding.
The file-open logic overlaps mmcif-007. A combined version was verified
with its resource ownership controls. The separate locale-sensitive file
selection issues are tracked in [compound files](compound-files.md).

## Verification and limits

Both locale suites run in isolation and restore the global, display and
format locale defaults in a finally block. English is repeated after
Turkish, Azerbaijani and German. The tracked `PIN` branches assert
unchanged Java behavior. Corrected expectations reside in separate review
overlays. Tests were compiled with `javac -proc:none` and selected via
`java -ea -jar junit.jar execute` with one `-c` per class.

* Seven parameterless tests passed on pin, release 2026.12.2, parent
  `4a80692d` and combined baseline `96c88f91` both before and after
  the respective changes. Pin observations passed twice.
* The two corrected suites on the unchanged parent failed exactly
  `fixedCodes` and `uppercaseSuffix`. Both independent controls passed.
  The two Java 8 examples were compiled and run in separate JVMs with
  English, Turkish and Azerbaijani language defaults.
* With both changes applied to the pin, 89 existing PDB, mmCIF and
  compound file tests passed. On the parent, a combined build with
  pdb-015, pdb-019, mmcif-007 and mmcif-008 passed all seven new tests
  and the four older header and ownership checks.
* Focused source evidence links 23 previously uncovered public signatures.
  No download API was invoked. The implicit constructor of the static
  `AminoAcids` utility has no instance behavior and remains uncovered.
