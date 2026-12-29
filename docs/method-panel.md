# Which tests actually enter each method?

The [first panel](method-windows.md) considered only components with no
declared dependencies and complete overlap. The [extended run](../scripts/method_panel.py)
takes every signature in the intersection of static test references
and suite-wide execution. It asks whether any one attributed test
enters that method in both execution orders.

## Reproduce

Use the project environment with the validation dependencies installed.
After a fresh coverage capture run the following from the root.

```sh
python3 scripts/test_method_windows.py
python3 scripts/test_method_panel.py
python3 scripts/method_panel.py --jobs 2
cp reports/local/method-panel.json reports/local/first-panel.json
python3 scripts/method_panel.py --jobs 2
cmp reports/local/first-panel.json reports/local/method-panel.json
```

The first six groups partition test classes by initial letter modulo
six. A seventh runs tests that inspect stack frames with fast throw
stack omission disabled. JUnit runs serially in each JVM. The reverse
selection runs in another JVM. The report records which groups changed
order. It records hits only within the test window. Work on other threads
and indirect calls during that window can contribute.

The [listener](../validation/differential/MethodWindows.java) resets
parent probes before each test and reads them on completion. A temporary
destination supplied through the test harness captures child JVM data
for the same window. Child launches can depend on previously cached
state. The report lists both the union of tests with child captures and
the tests where only one order produced such data.

[Runner and StateTrace](../scripts/protocol_hits.py) are counted as
two separate program invocations per pass. Each is replayed in a fresh
JVM. Runner checks the 36 original responses and decodes the 35 successful
identity codes again. StateTrace compares its output byte for byte with
the accepted traces. Both repetitions must agree on the targeted hits.
There is no attribution to individual requests inside either program.

For unresolved pairs a separate test subset uses temporary copies of
classes with first-instruction markers. Tests with child captures and
classes that explicitly depend on process or class location are deferred.
Exception paths and class initialization can differ in this smaller
process. Keep marker hits separate from the paired result.

## Independent checks

For dense squared distance, coordinate i varies by either zero or
2^i. Each differing bit contributes 4^i. Dilating the XOR bits into
even positions gives the integer answer for 4,096 ordered pairs.
Both argument orders are tested. For donor similarity, seven integer
directions of length five give 49 ordered comparisons. The squared
chord is 50 times one minus the cosine. Clipping the negative part
gives the directional contribution without calling the vector helper.
The [mutation checks](mutations.md) remove the final coordinate and
substitute the first donor's direction for the second.

These checks address two cases where an indirect execution and an
unexercised reference could previously satisfy the aggregate criterion.
Other matches can still reflect internal calls, shared fixtures and
unchecked results. The release gate requires separate scientific review.

## First full run on the 3,220-test suite

| Measurement | Result |
|---|---:|
| JUnit methods selected from the intersection | 3,218 |
| Protocol programs | 2 |
| Groups represented in the API inventory | 547 |
| Test or program roots with at least one paired hit | 3,209 / 3,220 |
| Matched references | 39,673 / 40,595 |
| Distinct signatures with a match | 8,046 / 8,050 |
| Pairs without a two-order match | 922 |
| Pairs entered in just one order | 33 |
| Additional first-instruction markers | 104 |
| Pairs deferred from the marker run | 159 |

All seven JUnit groups changed order. The classifier caches the results of
a child run. Whichever of changes and smallerChains ran first received
the child data for 15 references. These two windows account for 30 of the
33 differences. Three charge tests share a cache of MMFF parameter tables.
The 24 test windows with child data are the union over the two orders.
The command-line programs account for 16 and 36 paired references
respectively.

The four signatures without a stable attributed hit were equals on
ListWithIntVec and IntVec, ChargePoint.copyPharmacophorePoint and the
five-argument RandomForest constructor taking an attribute array.
Each was seen by the separate marker in a failure-path test. Equality
through JUnit assertions can execute code that is absent from explicit
source calls. No marker changes the JUnit or mutation verdict.
