# Smile datasets and summaries

[AttributeDataTest](../validation/java/src/test/java/AttributeDataTest.java)
checks the bundled `smile.data` types through row, column and response
operations. Both `RegressionTree` and `RandomForest` have constructors
that use attributes, x and y from an AttributeDataset. A deterministic
two-leaf tree exercises that path.

## Row and attribute controls

- Generic records use distinct IDs, names, timestamps and weights. The
  response has a numeric or nominal type. Missing numeric responses
  become NaN and missing integer labels become Integer.MIN_VALUE.
  Short, exact and oversized output arrays are checked with their
  respective missing-value padding. Type mismatches are rejected.
- Open nominal attributes assign codes in insertion order. Closed
  dictionaries reject new values until reopened. Integer codes are
  checked against independent class names, including a predictor whose
  dictionary is in reverse alphabetical order. Weights are checked as
  stored metadata. No training-weight interpretation is assumed.
- Head, tail and half-open row ranges share records. Removing a row
  from a slice leaves the source list intact. Selecting columns in a
  different order and removing a column preserve labels, timestamps,
  weights, names and row descriptions while allocating new x arrays.
  Generic records cannot be inserted into an AttributeDataset in place
  of its Row type.
- The summary order statistics use zero-based indices floor(n/4),
  floor(n/2) and floor(3n/4). For 8, 2, 4, 4 the six expected entries
  are 2, 4, 4, 4.5, 8, 8. Ties and the upper median for even samples
  are intentional. The proposed change preserves the order of arithmetic.

## smiledata-001 · two summary effects

`namedValues` follows three values through `AttributeVector.summary()`.
A, B and C start with 9, 1 and 5. Selection rearranges the underlying
values to 1, 5 and 9 while the names stay in place. The proposal uses
one temporary copy for the six statistics. The low-level selection
methods retain their in-place contracts.

`predictionOrder` uses feature values 0 through 5. Responses are 8 for
the first three and 2 for the last three. Splitting between 2 and 3
gives two constant leaves with zero residual error. Summarizing a
response vector extracted from this dataset and reusing its values to
fit the same features reverses all six predictions. The initial dataset
remains unchanged. After correction, both fits predict all six original
responses. No existing OCL caller of the summary method was identified.

`summaryRows` checks source datasets with one, six and seven predictors.
The table owns the six statistic columns, but individual summary rows
are created by the original dataset. Printing a single row can therefore
show input headings or throw on a seventh value. Adding each row through
the result binds it to the correct columns. The original name and
description of each feature are retained.

## Date encoding limitation

Date attributes reinterpret millisecond bits as doubles. UTC 1970-01-02
encodes 86,400,000 and round-trips. UTC 1969-12-31 encodes −86,400,000.
On the tested JVM, `doubleToRawLongBits` recovers this exact signed
integer, but the double is NaN. Both `toDate` and `toString` return null
for it. Canonicalization via `doubleToLongBits` loses the payload.
This is recorded as a representation limitation. Changing which NaNs
mean missing, or how existing dates are stored, requires a compatibility
decision separate from the summary change.

## Focused verification

JUnit Console with assertions and `-c AttributeDataTest` passed 11/11 on
pin `8b796f0e`, comparison `4a80692d` and combined trial `ec94cac2`,
both with the original observation tests and with the pooled correction
and its separate `PIN = false` suite. The corrected expectations failed
exactly the three tests above on each unchanged build. The Java 8 draft
example printed A 1.0 and caught an index exception before the change.
Afterwards it printed A 9.0 and all six summary headings and values.

With `PublicSignatureTest.twoLeaves`, 12/12 passed on pin and on the
patched combined trial with one active processor, German language and
UTC. No checks were skipped.
