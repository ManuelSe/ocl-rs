# First use of descriptor decoding tables

**descriptor-004** remains pending on the pin. Two threads use separate
instances. No mutable instance or molecule is shared. The small input
`"9"` represents the single count 9 by its position in the six-bit
alphabet. It has no repeated characters, yet the run expansion pass
still looks up each symbol.

## Reproduction on unchanged classes

The [constructor](../upstream/openchemlib/src/main/java/com/actelion/research/chem/descriptor/DescriptorEncoder.java#L58-L77)
uses the volatile reference sDecode to determine whether initialization
has finished. At line 65 the reference is visible before the entries
and the other table are ready. The second constructor can skip the
synchronized block. Reading the first volatile reference cannot publish
writes made after that assignment.

With the JDK 21 debugger, start a second thread that waits for a volatile
boolean, then constructs a new DescriptorEncoder and calls
`decodeCounts("9")`. The main thread constructs its own encoder, waits for
the second thread to finish and makes the same call. Set a modification
watchpoint on sDecodeMultiple during class preparation, suspending only
the writing thread. At that event set the waiting thread's flag. Leave the
writer paused until the reader reports completion. Then resume the writer.
No library field is altered.

This reproduced a NullPointerException in decodeDuplicateBytes at line 500
on the pin, 24c640de and 45b1a43f. At the stop sDecode was nonnull and
sDecodeMultiple was null. The first decoder later returned [9].
The exception was observed at a controlled interleaving. Its frequency
in ordinary workloads is unknown.

## Repeatable test and comparison

Run `python3 scripts/project.py test-java` after setup and inventory.
[PublicationAuditTest](../validation/java/src/test/java/PublicationAuditTest.java)
checks all 64 counts and two run codes in ordinary use. To avoid scheduler
dependence it also loads a separate copy of the class with the existing
validation ASM library. The copy invokes a second constructor and decode
just before the constructor writes sDecodeMultiple. This models the
fast path observed above. A single-thread replay alone would not
demonstrate that another thread can reach that path. The debugger run
provides that separate check. The normal class remains untouched.

A proposed fix fills both arrays during class initialization. The default
public constructor retains its original signature. A reader started at
the watchpoint must now wait for class initialization, so the writer
was resumed after signaling the reader. Both calls returned [9] on each
comparison build with the replacement class compiled using
`javac --release 8`. Both JUnit methods passed against each original.
Requiring a working second reader failed only the first-use test before
the patch and passed both tests afterwards.

A separate challenge used 64 isolated class loaders and a barrier for
24 simultaneous constructors per loader. Each patched decoder expanded
`"!9:"` to [0,0,9,63,63]. On the pin before and after the change,
4,096 triples of count arrays, int fingerprints and long fingerprints
round-tripped exactly with Java Random seed 4208. The public declarations
reported by `javap -public` matched. Shared use of a single mutable encoder
remains outside these tests.

## Java 17 follow-up

The hosted Java 17 job on [PR 245](https://github.com/Actelion/openchemlib/pull/245)
received HTTP 429 while resolving JavaFX. On commit a2b9507c, the
Maven wrapper built all 911 sources offline with cached dependencies
using Ubuntu OpenJDK 17.0.21.1. Both corrected PublicationAuditTest
methods passed under that runtime. The local JAR SHA-256 was
`62f32f5e4bc1febadd7d8f6d47382db8332df6541fee086a4e870955d7415025`.
This checks Java 17 compatibility independently of the hosted Zulu
download path. The original CI failure remains on GitHub.
