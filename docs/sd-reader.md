# SD record streams and compound file readers

[SDReaderAuditTest](../validation/java/src/test/java/SDReaderAuditTest.java)
adds eight JUnit tests on pin `8b796f0e9e24d0e216baf42419806ed62f863ccf`.
Run `python3 scripts/project.py test-java` after integration. All records
are synthetic. Disk cases use JUnit temporary directories.

## Chemistry and record boundaries

- Two hand-written structures share a stream. The V2000 record contains
  carbon-13 formaldehyde, one C=O bond and two implicit carbon hydrogens.
  The V3000 record contains methylammonium, one C–N bond, three implicit
  carbon hydrogens and a positive nitrogen. Check the graph independently
  of atom order on the SD molecule and after decoding the parser's IDCode
  and coordinates together. Read those two properties in opposite orders
  on successive records. The first molecule must remain usable after EOF.
  These checks do not assert absolute coordinate fidelity.
- Read LF, CRLF and CR input through a buffered reader. Compare both raw
  blocks after newline normalization, including the record terminator in
  the data block. Require a multiline Greek note, leading zeros, exact
  field-name case, MACCS-II DT123 and null for absent cells. The first
  title survives as the molecular name while the record ID is available
  separately. The second title is empty and the molecule takes its ID.
  A separate ID-only projection skips the first structure without parsing it.
- Field discovery preserves first appearance. On two records, limits 1
  and 2 give an unknown count of −1. Limits 3 and Integer.MAX_VALUE allow
  the reader to observe EOF and return 2. The documented discovery pass
  consumes the parser. Iterate on a new reader with selected columns.
- Repeat the read through both File and String constructors, including
  explicit column lists, UTF-8 BOM handling, gzip and a two-entry ZIP.
  The ZIP reader uses the first entry. No assumption is made about
  directory entries or malformed archives.
- Separately export a tetrahedral F, Cl, Br and I substituted carbon,
  verify the V2000 chiral flag and clear only that flag. Setting
  setAssumeChiralTrue before parsing restores the absolute assignment
  and original IDCode. With the flag left unset, require AND grouping
  and a distinct IDCode. This is a metamorphic test of stereochemical
  interpretation, independent of the hand-written graph checks.

## Three discrepancy witnesses

The pin tests characterize observed failures. Separate corrected witnesses
require the intended behavior and remain outside accepted reference data.

### sd-001 · Compressed SD factory selection

[CompoundFileHelper](../upstream/openchemlib/src/main/java/com/actelion/research/chem/io/CompoundFileHelper.java)
distinguishes plain, gzip and ZIP SD types.
[CompoundFileParser.createParser](../upstream/openchemlib/src/main/java/com/actelion/research/chem/io/CompoundFileParser.java)
only selects plain SD or DataWarrior, then dereferences the parser.
The same valid archives work through each SD constructor. The proposed
change recognizes both compressed types and returns null when no parser
is available. Check both molecular graphs, unsupported extensions,
missing paths and plain SD and DWAR controls.

### sd-002 · Missing descriptor handler

[DescriptorHandlerFactory](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/DescriptorHandlerFactory.java)
documents null for a missing or invalid name. Both standard factories
return null for a null or unknown name. The common parser tries to use
that result for calculation. A stored DWAR descriptor also requires a
handler for decoding. With a descriptor map present a null key can fail
even earlier during sorted lookup.

Return null for these unavailable requests. Preserve the existing null
result without a factory and check calculation of distinct eight-word
FragFp fingerprints on the two molecules. For the stored path, use a
versioned FragFp column linked to an ethanol structure, confirm decoding
with the default handler and switch to a factory without a matching
handler. The fingerprint comparisons check routing and consistency,
without independently validating the fingerprint algorithm.

### sd-003 · Closing and open-state reporting

Counting readers distinguish physical closure from a reported open state.
SD and DWAR close their readers on explicit close and EOF but leave the
field set. SD field discovery has the same effect. ODEFileParser shadows
the inherited reader field, so isOpen returns false during iteration
and the inherited close ignores the active reader. A second row can
still be retrieved after explicitly closing the ODE parser.

Use the inherited reader throughout, clear it on close, route automatic
closure through the same method and skip SD scans on a closed reader.
Early close and repeated close are covered. A separate patched check
repeated empty ODE initialization, normal two-row ODE exhaustion and
SD discovery after explicit close 100 times, with one underlying close
per reader. Recovery from exceptions thrown by close was not evaluated.

## Verification

All eight pin tests passed twice with assertions enabled using JUnit
Console. The corrected suite passed twice with all three candidate
patches compiled using Java 8 compatibility and placed ahead of the
original JAR. Both suites passed on their corresponding builds with
assertions disabled and on 8172df5a with assertions enabled. Swapping
the two suites between builds failed exactly compressedFactory,
missingHandler and closeState in each direction. Each individual patch
also passed its corrected witness and the associated control. The
remaining five tests serve as controls in the combined runs.
