# External torsion tables

[TorsionResourceTest](../validation/java/src/test/java/TorsionResourceTest.java)
sets the external folder before initialization in a fresh class loader.
No test changes the default path in the main JVM. A single asymmetric
torsion has two peaks, separate ranges, frequencies summing to 100 and
72 different counts. Each count is its one-based bin number. Loading
both modes, angles first or bins first must preserve every entry. The
zero merge span prevents averaging. Data from a successful first read
are cached even if the file subsequently changes.

## torsion-005

A nonnumeric angle is rejected. When the invalid token occurs on the
second row, the complete first row is still visible. Replacing the data
and repeating initialization leaves the first row unchanged at 30° and
150° instead of reading 35° and 155°. With bins already loaded and the
first angle invalid, a newly allocated array containing 0° survives the
exception and retry. This is not the angle written to either file.

Stage the new rows, close the readers, retain the previously loaded mode
and only then update the mode flags and clear the inversion cache.
I/O errors retain the existing reporting policy and skip the merge.
The staging map uses additional temporary memory. Reads concurrent with
initialization, unequal ID sets across files and replacement of successful
loads are outside this proposal.

The current parent, combined tree, reference and following release each
passed the four original checks. Two checks failed on each with the
corrected expectations. Four passed with the proposed parent class
and its companion TorsionInfo overlaid on each build. That overlay
already includes the earlier torsion fixes. The draft diff is relative
to the parent that contains them. No internal caller of setResourcePath
was found. Conformer generation and statistical potentials use the
different modes, typically from bundled resources.

The main JVM checks symmetry and normalization directly to establish the
full circle convention used for the expected arrays. The method map
attributes these calls. Loading, retry and data queries in Tables are
invoked reflectively. Their assertions run in the test suite, but no
direct call credit is claimed for reflective dispatch.
