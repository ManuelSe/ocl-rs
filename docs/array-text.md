# Array conversion and row widths

[ArrayTextTest](../validation/java/src/test/java/ArrayTextTest.java)
uses [ArrayUtilsCalc](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/calc/ArrayUtilsCalc.java)
directly. Run `python3 scripts/project.py test-java` for the observations.
The earlier [statistics panel](array-calculations.md) covers the same class.

## Checks

- **arraycalc-007**. For lengths 0 through 32, compare every offset
  between minus and plus one length with a standard list rotation
  in the opposite direction. Reduce before negating to avoid overflow.
  The pin throws for four distant offsets on three entries. The
  candidate also checks 132 extreme or distant combinations.
- **arraycalc-008**. The minimum signed integer requires 11 positions.
  In a rectangular table every right edge should align. The pin
  underestimates the width when taking the absolute value as an int.
- **arraycalc-009**. A zero-width first row suppresses the fill of
  subsequent entries for all four primitive types. Reversing those
  widths gives a partial write followed by an exception for integers.
- **arraycalc-010**. Plain integer and double text and the aligned
  integer formatter omit the last value of a longer second row.
  A short second row instead causes the two-array overload to fail.
  The combined proposal computes the maximum width over every
  present value, including the minimum signed integer.
- **arraycalc-011**. String list conversion should preserve every
  row length. The first row currently determines padding and
  truncation errors, and an empty outer list fails at index zero.
- **arraycalc-012**. With a nonpositive step the newline loop does
  not advance towards the end. A one-item list aborts at the
  thirteenth size request, preventing unbounded allocation. A valid
  width terminates before that guard. Rejecting invalid widths also
  changes the old empty-list result for that invalid argument.

No rectangular restriction is documented for these conversions.
The proposals preserve rectangular inputs and process each row as
supplied. Null rows remain outside the tested contract. The only
qualified set call located in production uses one dimension in
MCSFast. No production use of the affected two-dimensional overloads
was found in that search. External consumers might rely on padding.

The remaining tests cover independent copies, Java narrowing and
signed zeros, search and extrema, delimiter character sets, signed
bit strings and unsigned byte output. A German decimal formatter
intentionally exposes the ambiguity between decimal and field
commas. No locale policy is inferred from the rendering methods.

All 17 observations and the separate corrected expectations were
run on three unchanged builds, six individual fixes and the combined
candidate. All 20 runs had exactly the expected outcomes. Independent
fixed-width formatting agreed on 81 pairs of row lengths from zero
through eight, placing the minimum integer last in each nonempty
second row of the combined implementation.
