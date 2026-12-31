# Utility boundaries

## Byte ordering

For each pair of 58 nested byte arrays, compare the sign to the JDK
lexicographic order with nulls last at both levels. Include empty rows
and both extremes of the signed range. On the pin, 105 of 3,364 answers
have the wrong sign. In each case the second argument is a strict outer
prefix of the first. Both argument orders then compare as less than zero.
The isolated correction and combined build have zero differences.

UnsignedBytesTest checks all 65,536 ordered one-byte pairs separately.
ByteArray.compareArrays treats bytes as unsigned and supplies implicit
trailing zeros in the full comparison. Its explicit length overload
rejects a length beyond either input. ByteArrayComparator orders signed
bytes. Those rules agree on the pin, master and combined build for each
respective API.

## Lower impact boundaries

* PointGridTest enumerates by offset. The pin returns an empty list
  for 48 small rectangles reaching Integer.MAX_VALUE along at least
  one axis. Check both argument orders, input preservation and exact
  traversal for these and 256 ordinary rectangles. Very large result
  allocations are outside this test.
* LineFindTest distinguishes a blank line from an empty stream. Only
  immediate EOF reaches the matcher with a null line. NoSuchFieldException
  is inferred from later EOF. The match limit, reader position, full-line
  matching and closed-reader exception are retained.
* DoubleInfinityTest checks the missing negative sign. A separate
  differential run preserves 28,840 other calls across 14 precisions
  and both trailing-zero settings. This is a compatibility check only.

Compile validation/differential/FiniteGrid.java with the reference jar
on the classpath and run FiniteGrid with assertions on and off. Compare
stdout byte for byte using the same JDK and LF line endings. The pin,
review parent, master, isolated formatting fix and combined trees before
and after these four changes gave the same SHA-256 digest
`f2c2e2b5598a2e2b57e698cd9f325ad5d576cda2e0b6c6e8e8993d5181384248`.

Each correction has its own test and negative controls. The four
examples were replayed on the pin, review parent, master, respective
isolated correction, prior combined tree and new combined tree.
The fixes address public utilities. No chemical data loss has been
demonstrated in a caller.
