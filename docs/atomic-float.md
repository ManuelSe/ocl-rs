# Atomic floating-point storage

[AtomicFloat](../upstream/openchemlib/src/main/java/com/actelion/research/util/concurrent/AtomicFloat.java)
is a public support type. A source search of the pin found no caller
outside the class. The [three tests](../validation/java/src/test/java/AtomicFloatTest.java)
call both constructors and all nine declared public methods. They cover
Java scalar and atomic semantics, with no claim about chemical accuracy.

## Bit patterns and conversions

For all 225 ordered pairs of 15 binary32 patterns, check replacement,
the previous value, and strong and weak conditional exchange. The
patterns include both zeros, smallest signed subnormals, the normal
boundary, signed finite extrema, infinities and three quiet NaNs.
NaN words have exponent 255 and nonzero fraction. Storage collapses
them to 0x7fc00000. The two zero signs remain distinct. Compare the
retrieved bits directly. The weak operation may fail even on equal
bits. Check its reported result against the resulting state.

The twelve numeric cases check exact widening, truncation toward zero,
saturation at both signed integer limits, and the integer zero required
for NaN. Signed zero remains visible through doubleValue. No floating
point tolerance is used.

## Concurrent exchange

Four workers start from a common barrier. On one variable only one
worker can replace negative zero with its own positive label. On a
second variable each worker exchanges its label for the current value.
The four returned labels and final value must contain exactly zero
through four. Follow predecessor links from the final value. They must
visit four positive labels before reaching zero. This rules out a
disconnected cycle even when the multiset of outputs is correct. No
specific interleaving or common ordering of the two variables is
required. Timeouts fail the test and the executor is shut down on exit.

Each run covers 16 rounds. Twelve separate JVMs, three at each active
processor count 1, 2, 4 and 8, passed the three tests. This exercises
192 rounds without proving all possible thread interleavings.
Run the integrated checks with `python3 scripts/project.py test-java`.
