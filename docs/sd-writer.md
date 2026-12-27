# Streaming SD records and field selection

[SDWriterTest](../validation/java/src/test/java/SDWriterTest.java) maps
the eight constructors and the write, flush and close paths in
`chem.io.SDFileWriter`. Each small molecule is constructed explicitly
from a carbon-13 atom double bonded to oxygen. Assertions cover both
the raw stream and the graph obtained from the parser. A reader and
writer can otherwise agree on the same formatting error.

## Controls

* Check the field order from LinkedHashMap, multiline UTF-8, missing
  values, a second record with no fields, default V2000 and explicit
  V3000. Check LF output, both record boundaries and signaled write
  failures. A closed writer rejects writes. A second close and a flush
  after close have no effect.
* Compare the Writer and OutputStream forms. Use the JDK gzip reader
  for both filename overloads, both formats and mixed-case extensions.
  Read all bytes, including the end of the compressed stream.
* Compare field projections and discovery on LF, CR and CRLF input.
  A data item has a header followed by data lines and a blank terminator,
  as described in [The SDfile Format](https://depth-first.com/articles/2020/07/13/the-sdfile-format/).
  The writer is used only to construct input. Expected field strings,
  order, graph and isotope are specified directly.

## Two parser differences

**sd-004** occurs when a title is `>  <title>`. The reader takes the
first line for a field and inserts an early end marker. Discovery reports
a spurious column. The correction preserves the three molfile header
lines and still accepts the tested missing end marker after the atom
and bond records. Truncated records with fewer than three header lines
are outside this test.

**sd-005** occurs inside a value. If notes contain `>  <ID>` and
`wrong` on successive lines, the ID becomes `wrong` followed by
`right` only when the notes are omitted from the projection. Discovery
can also report a nonexistent extra column. The proposed reader tracks
whether it is inside a value separately from whether it is storing it.
Missing blank delimiters remain ambiguous.

Eight tests passed on the pin and snapshot. Corrected assertions failed
exactly twice on the pin, release and unchanged snapshot. Each isolated
proposal removed its own failure. The cumulative build passed all eight.
A separate sweep on the cumulative build checked 192 record reads across
four titles (ordinary text, end marker, field header and record separator),
eight column subsets, two formats and three line endings. Every projected
value, title, atom count, discovered field list and record count matched.
No large-file throughput or interrupted compression claim is made.
