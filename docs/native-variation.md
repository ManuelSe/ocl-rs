# Native MDL variation records

[NativeReaderTest](../validation/java/src/test/java/NativeReaderTest.java)
writes a private directory using the layout inferred from the pinned
NativeMDLReactionReader. These files are structural fixtures. There is
no independently supplied REACCS or ISIS archive in this check.

## Order and relocation

Use one parent record with three child identifiers, 1, 2 and 3. The
one-word payloads are followed by links, with a zero link at the end.
Set the three child fields to 11, 22 and 33. Moving this chain and
updating its links must preserve the order and content of child fields.
Both negative-size and available-size headers are exercised. The
reaction and variation indices passed to getFieldData are zero based.
The public variation count takes registration number 1 for reaction 0.

At word offset one the pin reads 11, 33, 22. The second lookup uses the
link word 3. Moving to offset two or five changes the link to 4 or 7
and the second field goes missing. The same defect selects the wrong
catalyst from getReaction. The proposed correction steps over the link
for fixed one-word parents. Other record lengths remain outside scope.

## Import state

Calling getFieldNames prepares the field slots. The four text getters
are checked after getFieldData. The first experimental coordinate record
was fixed length. Reading starts after a length word, so the fixture
was corrected to store the count followed by the packed coordinates.
A separate test distinguishes opposite CHBrClF configurations using
the two encoded SEMA markers on the same atom order and coordinates.

With assertions enabled, bond generation fails before the first molecule
is returned because the decoded parity flag is missing. The candidate
marks the parities for bond generation and clears the helper flag again
for subsequent stereo perception. With assertions disabled the pin and
the correction preserve both distinct identities. With assertions
enabled the corrected reader also retains them.

In a separate Linux probe, the open handles targeting DR0001.DAT were
counted in /proc/self/fd immediately after constructing 32 readers on
one directory. The count rose from 0 to 32 on the unchanged parent and
remained 0 with the constructor stream closed. Garbage collection can
affect this observation. It is outside the portable assertions.

The correction needs review against a representative legacy database.
No claim is made about variable-length variation parents, yield fields
or complete stereochemistry recovery.
