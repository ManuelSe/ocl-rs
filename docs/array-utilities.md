# Array utility contracts

[ArrayUtilityTest](../validation/java/src/test/java/ArrayUtilityTest.java)
covers the public ArrayUtils overloads. Run `python3 scripts/project.py test-java`
on the pin. The collection cases check iterator order, duplicate membership,
primitive widths, nulls, append versus replacement and out-of-range indices.
The copy operations preserve runtime array types and shallow row identity.
All 15 cuts on a four-element vector are checked by index arithmetic.
String tests include signed zero, NaN and a supplied locale-independent decimal
format. Aggregation preserves Java overflow, signed zero, NaN propagation and
left-to-right addition. Test repeatability with a supplied random seed and
check permutations on all shuffle paths. No distribution guarantee is assumed.

## Three proposals

- **arrayutils-001**. Changing any one element of a length-one to length-five
  vector still produces a positive membership result. A continue statement
  advances the inner loop. Apply the existing equality test after the length
  check. Preserve null handling, exact matches later in the list, empty
  vectors and unequal lengths.
- **arrayutils-002**. For length three, −4 and −7 should have the same effect
  as −1. The pin throws before copying any values back. The two signed integer
  limits also throw. Compute the source index by floor modulus with a long
  intermediate. There are 168 forward and inverse pairs within one turn for
  lengths one to twelve. Shifting an empty array is a no-op.
- **arrayutils-003**. The nested maximum silently ignores a larger value in
  a longer second row. Short rows can throw. Compare to a flat maximum for
  negative-only inputs, empty rows and both width directions. No rectangular
  precondition is documented. Returning zero when every row is empty is a
  proposed extension of the empty outer array behavior. The existing
  one-dimensional use for pharmacophore weight selection is unaffected.

The targeted checks exercise the public utilities directly. Consequences
for external clients and acceptability of ragged inputs require review.
