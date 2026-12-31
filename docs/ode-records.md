# ODE record identity

[PR 363](https://github.com/Actelion/openchemlib/pull/363) was opened on December 31 for both findings.

[ODERecordTest](../validation/java/src/test/java/ODERecordTest.java) exercises
[ODEFileParser](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/io/ODEFileParser.java)
at the reference pin. `CompoundFileHelper.readStructuresFromFile` routes a
`.ode` file through this parser. The parser also explicitly recognizes native
DataWarrior file info and column properties. The separate DWAR reader is
covered in [DWAR tables](dwar-entry.md). The inherited reader lifetime issue
is already tracked as sd-003 in [SD reader controls](sd-reader.md).

## Independent expectations

The chemically distinct samples are carbon-13 formaldehyde and ammonium.
The former must contain one carbon-13 and one oxygen joined by a double
bond in either order. The latter must contain exactly one nitrogen carrying
charge +1 and four implicit hydrogens. SMILES parsing and IDCode generation
supply input only. Literal graph checks establish identity. Encoded 2D
coordinates are checked for transfer from the intended column. The two
FragFp marker strings check selection only and are never used as descriptors.

- `ordinaryRows` checks repeated reads within a row, explicit empty trailing
  fields, case-independent legacy labels, source to public field order, EOF
  and four distinct table terminators.
- `fileAndHelper` checks `File` and filename constructors and a headless
  import selecting the sample label. Three records give two named structures
  in input order and one error for the intentionally empty structure.
- `legacyColumns` checks a stale fingerprint, text without chemistry, quoted
  properties and the older `isIDCode` declaration.
- `singleStructure` checks one native structure with coordinates, a current
  fingerprint column and a text label produced with `DWARFileCreator`.

## Observations awaiting review

`rowTransitions` (ode-001) advances using the public `moreRecordsAvailable()`
method after decoding row A. The label and IDCode change to row B but the
cached molecule remains A. This occurs even on two full rows. `next()`
invalidates the inherited cache, which the direct legacy method bypasses.
Separately, `next()` accepts a short row containing just its label and leaves
all missing cells populated from the previous row. The proposal sends both
paths through the same cache invalidation and treats omitted trailing cells
like explicit empty cells. This policy is for an accepted short row. It does
not specify support for arbitrary malformed input. External subclasses with
custom advancement may depend on the old call direction.

`primaryColumn` (ode-002) writes two structures with distinct coordinate and
fingerprint columns. The second molecule and its fingerprint are returned.
The first molecule, coordinates and fingerprint appear among the text fields.
Reversing the declaration order in a literal two-structure header changes the
selected structure while the physical structure order stays fixed.
`CompoundFileParser.getIDCode` specifies the first structure column and
`getFieldNames` excludes chemical columns. The proposed selection follows
table order, matches children to the selected structure and omits other
explicitly typed columns from text fields. Code relying on the previous
text indices for those columns will see a change.

## Focused runs

Compile the class with `javac -proc:none` against the JUnit standalone JAR
and the selected OCL build. Run `java -ea -jar junit.jar execute -cp
classes:ocl.jar -c ODERecordTest`. The tracked `PIN` assertions characterize
the reference. A separate source copy with `PIN = false` checks the proposed
contract. Proposed classes and both PR examples were compiled with
`javac --release 8` and run ahead of the corresponding unchanged JAR.

| Build | Characterization | Proposed contract |
| --- | --- | --- |
| Pin 8b796f0e | 6/6 twice | 4/6 |
| PR base 4a80692d | 6/6 | 4/6 |
| Combined d761eb31 | 6/6 | 4/6 |
| PR base plus ode-001 alone | — | 5/6, primaryColumn fails |
| PR base plus ode-002 alone | — | 5/6, rowTransitions fails |
| PR base plus both | — | 6/6 |
| Combined plus both, either patch order | — | 6/6 each |

Only the two named methods fail on the unchanged builds under the proposed
contract. Both examples were run across all eight configurations. The row
example changes from `2 2 false` to `2 1 true` only with ode-001. The native
column example changes from `1 [Analyte, Label]` to `2 [Label]` only with
ode-002. Both proposals are suitable for review together. These checks do
not establish correctness of third-party subclasses or other file dialects.
