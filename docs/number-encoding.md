# Packed numeric arrays

The pinned Java encoders can lose a maximum or reject an input pair.
The [test](../validation/java/src/test/java/NumberEncodingTest.java)
records baseline behaviour separately from the corrected expectations.
A single local S2-A draft groups three related width boundaries.

| Input | Baseline | Proposed encoding |
| --- | --- | --- |
| 10¹² and 10¹² + 1 at 13 bits | Both decode to 10¹² | Maximum is one ulp below the input |
| Zero and one at 64 bits | Maximum decodes to about 0.5 | Both exact |
| Integer.MIN_VALUE and zero | IllegalArgumentException | Both exact |

A padded maximum can round back to the input. Scaling then produces
one more than the last code. At 64 bits positive codes also saturate
at the signed long limit. For integers a difference with bit 31 set
is interpreted as negative during width selection.

## Independent checks

The [reader](../scripts/number_grid.py) expands run lengths and extracts
fields without calling the Java library. Integer differences need the
bit length of the mathematical span. Floating point error is bounded
by 1.000002 times the original span divided by two to the precision
power, plus four ulps at the larger absolute endpoint. This allows
for padding and arithmetic rounding. Distinct endpoints must retain
their order even if that bound alone would permit a tie.

| Arrays | Count | Baseline exceptions or excessive errors | Identical encoded records |
| --- | ---: | ---: | ---: |
| Integer | 876 | 260 | 616 |
| Double | 2,304 | 372 below 64 bits and 24 at 64 bits | 1,341 |
| Float | 1,344 | 6 at 64 bits | 1,338 |

All corrected rows passed. The reader checked 945 top codes directly
and nine adjacent double pairs exactly. A changed encoding and a
failed tolerance check are counted separately. Each decoder could
read the other build's output. Lost historical values are irrecoverable.

## Reproduction

Compile [NumberGrid](../validation/differential/NumberGrid.java) against
the pin. Set BEFORE and AFTER to classpaths containing the driver and
one library each. The isolated fix is a6a272c90 on 4a80692d.

```sh
java -ea -cp "$BEFORE" NumberGrid >before.tsv
java -ea -cp "$AFTER" NumberGrid >after.tsv
java -ea -cp "$BEFORE" NumberGrid after.tsv | cmp - after.tsv
java -ea -cp "$AFTER" NumberGrid before.tsv | cmp - before.tsv
python3 scripts/test_number_grid.py
python3 scripts/number_grid.py before.tsv after.tsv | cmp - reports/number-encoding.json
```

The [report](../reports/number-encoding.json) binds both captures and
the reader by digest. Repeat with assertions disabled. The pin, release
and development builds, master at 46b34fc3 and the prior combined
build matched the baseline. The isolated and combined changes agreed.

In both assertion modes, 184 related codec, descriptor, shape and
volume tests gave identical outcomes in each of three paired builds.
No affected experimental volume has been identified. Inputs with
nonfinite padded bounds and changes to constant integer array handling
are outside this comparison.
