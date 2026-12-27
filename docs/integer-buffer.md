# Integer buffers and fragment storage

[IntegerBufferTest](../validation/java/src/test/java/IntegerBufferTest.java)
checks the Java `util.datamodel.IntArray` used by fragment pools,
descriptor data and the two numeric encoders. Capacity is measured
in integers. Bulk byte insertion sign-extends each value. The
constructor taking an array and the occupied prefix returned by
`get()` expose mutable storage. The copy constructor is independent.

## Controls

A seeded ArrayList model checks 512 edits, including every occurrence
of a removed value. Compare order, sum as a long, maximum, membership
and length after each edit. Sorting after shuffling must recover
the sorted model. Other tests cover signed extrema, zero padding,
shrinkage, byte insertion, stream versus delimited text input, and
position-independent equality of identical copies. No random shuffle
order is prescribed.

## Proposed changes

| Finding | Observed on the pin, release and snapshot | Proposed behavior |
| --- | --- | --- |
| intarray-001 | A zero growth step prevents a full zero- or one-slot buffer from expanding. | Use at least one additional slot even for restored buffers. |
| intarray-002 | The five-digit mask leaves only 20 bits set. | Fill all 32 bits. No call site requiring a 20-bit field was found. |
| intarray-003 | Resizing to the current length returns null. | Retain the array. The encoder call sites double the length. |
| intarray-004 | In ar-EG a UTF-8 record with a negative number cannot be parsed. | Use decimal integer tokens for persistence and keep localized display. |
| intarray-005 | Equal contents can fail a set lookup and comparisons with null or unrelated values throw. | Compare compatible objects only and calculate the hash over occupied values at lookup time. |

Only the formatting locale is changed in the locale test. It is
restored in a finally block. Direct edits to the exposed array explain
why invalidating a cached result only in setters would be insufficient.
The proposed lookup performs linear work and gives each calculation
its own working storage. Repeated lookups in FlexophorePoint merit
performance review. Mutation while stored as a set key remains unsupported.

The five Java 8 examples were run on the pin, release, snapshot,
isolated patches and cumulative changes. A local compatibility replay
constructed 1,000 arrays with Java Random seed 76 and lengths i modulo
128, using nextInt values. Serialized records agreed byte for byte
on the snapshot, isolated equality proposal and combined build.
For each build 100,000 parallel lookups on unchanged arrays agreed
with sequential values. Concurrent mutation was outside the check.
