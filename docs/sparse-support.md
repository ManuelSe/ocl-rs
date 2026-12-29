# Integer sets, sparse matrices and labelled tables

[SparseSupportTest](../validation/java/src/test/java/SparseSupportTest.java)
checks three independent data structures. File operations use JUnit
temporary directories. Formatting uses an explicit root-locale number
format or restores the original formatting locale after the test.

## hashsetint-001 · empty fragment copies

`SubGraphIndices` copies its integer set through the array constructor.
A copy of a cleared fragment should be empty and ready to receive an
atom index. The logarithmic sizing calculation for zero leaves no bucket
for the first lookup. Membership, removal and insertion throw for zero
capacity, an empty list and an empty array. The proposal sizes zero
like one. The example changes from an index exception to counts 0 and
1 for the original and copy. This is independent of the earlier
[subgraph proposals](subgraphs.md).

The reference model is a JDK set. It checks signed extremes, colliding
multiples of 32, duplicates, removals, clear, exported snapshots and
reuse. Seed 291 drives 4,096 operations for each of three initial
capacities. Bulk addition returns true only when every entry was added.
Membership is compared independently of iteration order.

## matrixsparse-001 · last coordinate

A coordinate file with the two triples `0 0 1` and `2 4 -3.125`
defines at least three rows and five columns under zero-based indexing.
Both file constructors infer exactly that shape with a final line feed.
Without it the second entry disappears, giving 1 × 1 and NaN for
the missing coordinate. The one-record limit should exclude the second
entry in either case. A one-record file without a line feed is also
checked independently. No internal caller of these constructors was found.

The proposal reads complete lines through a shared JDK UTF-8 reader.
The numeric fixtures are ASCII. LF and CRLF retain their behaviour,
bare CR becomes a separator and a final complete record is read at EOF.
The triple tokenizer still rejects empty and whitespace-only records.
A blank line after a positive limit is never parsed. A malformed final
line can now raise the same error as a malformed interior line.

The independent dense model has 101 × 103 positions, with over 10,000
assignments to cross the storage growth boundary. Unset positions are
NaN. Explicit positive and negative zero remain distinct. Updates replace
the value observed for that coordinate while preserving its insertion
position in the text representation. Reinitialization retains the shape.

## tablemodel-001 · exported fields and name changes

A three-row table with two columns contains (12, 3), (1, 23) and
(missing, 4). Independent expected bytes include a header, two tabs
per data row and a blank first field in the third row. The pinned writer
uses the row index for field separators. It adds a trailing tab on the
first row, joins the second pair into 123 and loses the third row's
blank field. The corrected writer uses the column index.

Changing X to Z also leaves the old name addressable. The same occurs
on the row axis. The proposal removes the old mapping if it still
points to that position and restores a remaining duplicate if present.
This can require a scan on rename. Unknown labels still have the existing
lookup behaviour. No general quoting rules for embedded tabs are added.

`PPNodeSimilarity` constructs these tables for diagnostic printing. Its
two-decimal matrix format, aligned output and the separate LaTeX renderer
are checked. No direct internal call to the file writer was identified.

## Focused verification

JUnit Console with assertions enabled and `-c SparseSupportTest` passed
9/9 on pin `8b796f0e`, comparison `4a80692d` and combined trial
`f161e104` under original expectations. The separate `PIN = false` suite
passed 9/9 on each with all three corrections and 5/9 on each unchanged
build. On the comparison build the isolated set and matrix corrections
each gave 6/9, and both table corrections together gave 7/9. The three
patches affect separate files. The Java 8 examples were exercised on
each configuration.

Under German formatting defaults 9/9 passed on pin and on the patched
combined trial. With SubgraphTest, NodeSimilarityTest and IOCLTest,
35/35 passed on both with no skips.
