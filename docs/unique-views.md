# Original order, chemical keys and error reports

[UniqueViewsTest](../validation/java/src/test/java/UniqueViewsTest.java)
uses two in-memory SD records and synthetic graph and error data.
The two proposed changes concern public support APIs. No affected
production chemistry output has been established.

## Controls

- `fieldDiscovery` introduces Yield and Acid in the first methanol
  record, then Batch and another Yield. SDFileParser deliberately
  retains first appearance order. Reopen the text with the discovered
  column layout and check values in their original positions. Verify
  the sorted and original indices separately, including an absent Base
  key. A repeated string returns −1. The SD and RD readers append to
  fresh UniqueStringList instances.
- `chemicalKeys` compares IDCodeCoord entries by chemical IDCode alone.
  Reversing the traversal of acetic acid must select its original row,
  even when the input row number differs. A carbon-13 substitution and
  the two enantiomers of 1-chloro-1-fluoroethane remain distinct.
  Compare both views with a separately ordered list of original objects.
  No internal user of the generic UniqueList was found.
- `distanceRanks` uses the four-atom path. Squared distance sums are
  14, 6, 6 and 14, so the interior atoms tie for centre and the endpoints
  tie for periphery. ExtendedMoleculeFunctions sorts IntegerDouble pairs.
  Check both rankings, independence of a copied pair, and value export
  with explicit decimal symbols. Only finite scores were tested.

## uniquelist-001 · editViews

Adding a key with addIfNew changes only sorted storage. A positional
duplicate can appear twice in original order. A rejected position can
leave a new sorted key. Removing index zero from [7, 6, 8] leaves all
three values in original order and [7, 8] sorted. Both clear operations
leave old entries in the original view.

The proposed repair treats remove(i) as removing get(i), here 7, and
returns the existing original index for a duplicate positional insert.
Both choices need review because the position conventions are implicit.
The wrong membership is clear under either convention. Keep S2-B.
The patch assumes stable comparison keys and initially consistent lists.
Recovery of damaged or serialized data is outside this check.

For corrected builds, 1,500 edits seeded with 811 alternate insertion,
duplicates, removal, reset and conditional append. A separate ArrayList
is searched linearly without regard to case. A copy is sorted after
each step. Compare both arrays, both sets of indices and the count.

## errorreport-001 · noFrames

Empty stack traces are explicitly handled by ErrorHashMap.add using
the message as a key. Two reports of a missing atom and one of a bad
bond form two groups. Full rendering includes counts two and one.
Short rendering throws when it reads the absent first frame. The
proposal retains both messages, skipping only that frame. Keep S1-A.
An ExhaustiveMCSGeneratorParallel worker allocates this collector.
No use of this formatter by that worker was found.

The `reports` control supplies two named frames and checks that short
rendering includes only the first. Adding one collector to another
currently adds a single occurrence per group. This is characterized
without assuming a frequency-preserving merge contract.

## Verification

Compile with JDK 21, the OCL JAR and JUnit standalone. Run
`java -ea -jar junit.jar execute -cp classes:ocl.jar -c UniqueViewsTest`.
For the corrected column use a temporary source copy with `PIN = false`.
Compile changed classes with `javac --release 8` against the selected
JAR and put the resulting classes first on the classpath.

| Build | Pin assertions | Corrected assertions |
| --- | --- | --- |
| Pin 8b796f0e twice | 6/6 | 4/6 |
| Parent 4a80692d | 6/6 | 4/6 |
| Integration 319240f1 | 6/6 | 4/6 |
| Parent plus list repair | 5/6 | 5/6 |
| Parent plus short report repair | 5/6 | 5/6 |
| Both proposals on each of the three bases | 4/6 | 6/6 |

All four controls passed in every run. Only the corresponding changed
expectations failed. The exact Java 8 snippets were run on all builds.
The list output changes from [8] to [8, 6] and [Yield, Batch] to [Batch],
with sorted [6, 8] throughout. Short reporting changes from a caught index
exception to true. No tests were skipped. These are local pending drafts.
