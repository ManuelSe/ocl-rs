# Molfile streams and coordinate scale

[MolfileStreamTest](../validation/java/src/test/java/MolfileStreamTest.java)
covers the V2000 and V3000 writers, file, buffer and reader paths.
Run `python3 scripts/project.py test-java` on Linux with procfs.

## molfile-005

With `parse(StereoMolecule, File)`, the reader is constructed inside
the method and cannot be closed by its caller. The descriptor is
still present in /proc/self/fd immediately after return for each of
four fresh paths. The first two have valid V2000 and V3000 records.
The others have a truncated header and an empty file. Samples
interrupted by garbage collection are repeated, up to five attempts.
This checks prompt release. The JVM can eventually clean up the stream.
The descriptor assertion is Linux specific.

The pin and 4a80692d returned four open descriptors, the isolated
try-with-resources change and the integrated patch returned zero.
The successful reads retain a carbon-13 double bond to oxygen.
The rejected records return false. Borrowed readers must still yield
the following sentinel line on both compact and target reads. The
compact file overload already closes its file on the successful route.

## Controls

A two-atom input has carbon at (1, −2) and oxygen at (3, −2).
The bond order is two. Explicit factors 0.5, 1 and 2 multiply the
coordinates without changing the input. Both writers are checked
against the supplied builder and the V3000 connection table against
the separate writer. The parser override for the chiral flag, format
detection and identity hydrogen map are also checked. This input does
not exercise actual hydrogen reordering or automatic scaling.
