# MMP files with optional property columns

[MmpReaderAuditTest](../validation/java/src/test/java/MmpReaderAuditTest.java)
checks the molecule block of matched molecular pair files.
[MMP](../upstream/openchemlib/src/main/java/com/actelion/research/chem/mmp/MMP.java)
writes four mandatory fields followed by any numeric properties. A valid
export can therefore contain exactly four columns. The reader validates
the declared length with a split preserving empty trailing fields.

**mmp-004 · noProperties.** A second split in
[MMPReader](../upstream/openchemlib/src/main/java/com/actelion/research/chem/mmp/MMPReader.java)
assumes the existence of at least one property. Reading index 4 of the
four-element array throws ArrayIndexOutOfBoundsException. The proposed
fix copies entries from offset four to the end of the validated array.
The empty range gives the required empty array.

The reduced fixture uses pentane with two aliases, blank coordinate fields
and no fragment or pair rows. The aliases must resolve to the same IDCode
and empty coordinate suffix. The propertyColumns control checks one and
three optional columns with populated and trailing blank fields. All
expectations use exact comparisons. A separate local test read two complete
six-compound exports from the [fragment panel](mmp-fragments.md), one
with an added synthetic numeric field. On the pin only the export with
the numeric field was readable. The corrected reader loaded both exports
with six structures and their declared property names.

Run `python3 scripts/project.py test-java` after integration. The focused
JUnit selection `-c MmpReaderAuditTest` passed twice on 8b796f0e and on
24c640de and 8172df5a. The corrected noProperties expectation failed
on the pin. With the change both tests passed on each revision. This
case covers a well-formed export. Malformed row recovery and property
statistics require separate tests.
