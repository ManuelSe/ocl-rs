# Java batch invariance

[BatchAuditTest](../validation/java/src/test/java/BatchAuditTest.java)
checks whether independent Java calls reproduce scalar results when work
is split across chunks. The executor, row types and error categories belong
to the test harness. The test makes no claim about a future native batch API.

## Inputs and checks

The 19 synthetic rows have distinct, deliberately unordered integer IDs.
They include 13 valid rows, four malformed strings, one missing input and
a pentavalent carbon. Two input IDs share the same ethanol string. Two
others share the same malformed ring. A duplicate ID is rejected before
submission. Each row is evaluated independently.

- The fixture specifies statuses and explicit atom and bond counts by
  inspection. Ethanol and phenetole retain identity on traversal reversal.
  Inverting a defined stereocenter or adding carbon-13 changes the IDCode.
- Missing input is handled before parsing. A null result from the
  [SMILES convenience parser](../upstream/openchemlib/src/main/java/com/actelion/research/chem/SmilesParser.java#L149)
  is classified as rejected. This API suppresses the underlying exception.
  The pentavalent carbon parses and then fails validation. Only the
  specific valence message is collected. Unexpected validation exceptions
  propagate to the caller.
- Successful rows carry an IDCode, atom and bond counts, and eight signed
  64-bit [FFP512 words](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/DescriptorHandlerLongFFP512.java).
  The scalar Java results supply the exact comparison values. The validity
  mask is derived from the status. Errors have no payload. On the pin,
  methane has a valid all-zero fingerprint, which illustrates why a zero
  vector alone cannot represent failure.

## Work distribution and bounds

Scalar evaluation creates a fresh parser and descriptor handler per input.
Batch workers create both per chunk and reuse them across successful and
failed rows. No mutable molecule is shared by the harness. The coordinate
seed is `0x5eed0000L + input ID`. The tests compare chemical results and
do not assert coordinate identity.

One matrix uses 1, 2 or 4 workers, chunk widths 1, 3, 8 or 32 and two
deterministic submission shuffles (17 and 91). These 24 runs compare
456 ordered rows. Width 32 tests a single short chunk. Each window
submits at most one chunk per configured worker. Results return to the
original offsets. Additional checks reverse the input on three workers,
retry six individual IDs covering all statuses, and exercise empty inputs
and invalid limits.

A batch has a shared ten-second deadline. A blocked worker is simulated
with a latch after a successful calculation. Expiry cancels the future,
and interruption is observed before retry. Another control injects a
worker exception. Neither produces a chemical error row. An unsuccessful
batch returns no partial list. Shutdown waits at most five seconds and
each test has a 30-second JUnit timeout. This checks cooperative cancellation
of a blocked task. It cannot guarantee interruption inside arbitrary OCL code.

Eight negative controls remove a row, duplicate an ID, swap two failures,
change a failure category, attach methane's payload to an error, truncate
a fingerprint, replace an IDCode with its enantiomer's or flip a sign bit.
Each corruption must fail the ordered comparison.

## Verification

The five methods passed twice with Maven on 8b796f0e and twice with JUnit
Platform on 24c640de, with zero skips. The snapshot JAR SHA-256 was
`5c9118afd0041abafac9c920da11f8e7338b2706050f79c66f3fa2ab8b909942`.
Each comparison uses the scalar results of the same build. The source
inventory resolved 11 Java signatures per method. After inventory integration
run `python3 scripts/project.py test-java` for the pinned suite.

The matrix exercises warmed descriptor use and a bounded in-memory input.
Cold-start races, large streaming corpora, forced process termination,
resource quotas and performance scaling are outside this check.
