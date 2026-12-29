# Do the same tests account for both signals?

The [component queue](component-readiness.md) was initially assembled
from two separate measurements. A test can name an operation through a
helper that takes another branch, while a different test calls the
operation internally. This panel pairs execution evidence with the
name of the individual test that produced it.

## Procedure

After a matching coverage-java capture run from the project root.

```sh
python3 scripts/test_method_windows.py
python3 scripts/method_windows.py
cp reports/local/method-windows.json reports/local/first-windows.json
python3 scripts/method_windows.py
cmp reports/local/first-windows.json reports/local/method-windows.json
```

The [driver](../scripts/method_windows.py) selects components with no
declared dependencies for which every public callable has a test
reference and an entry somewhere in the suite. The input receipt binds
the test, build, API scope and grouped counters. Compile fresh test
classes and run the corresponding JUnit methods serially in two JVMs.
Reverse the method selection order on the second launch. JUnit may
group related methods, so verify whether the observed orders differ
without assuming exact reversal.

The [listener](../validation/differential/MethodWindows.java) resets
JaCoCo at the beginning of each test. On completion it reads execution
data before the next test starts and analyzes the matching original
classes from the pinned JAR. Keep the complete descriptor, including
the return type. Count an attributed pair only if the method has a hit
during that same test in both orders. Calls from other threads can
contribute during the window. Internal calls can also account for
coverage. This cannot prove a particular source expression ran or
that the result was checked. See [receiver tracing](receivers.md) for
the complementary call-site experiment.

## Dependency-free panel

| Measurement | Result |
| --- | ---: |
| Components | 48 |
| Test methods | 634 |
| Public callables with at least one paired test | 489 / 489 |
| Test methods with at least one paired hit | 631 / 634 |
| Pairs with a hit in both runs | 1,896 / 1,922 |
| Pairs with a hit in only one run | 0 |

A thrown exception can bypass the first JaCoCo probe. Diagnose the
remaining 26 pairs using separate temporary copies of just the relevant
classes with a marker inserted before the first instruction of every
method. The reference JAR remains untouched. Run the corresponding
test subset in its own process. This records 19 further entries. Of
those, 17 are little-endian stream calls in failure controls. Another
is an invalid string index. The last is Coordinates.distance during
AtomicTableTest.lookupBoundaries. A hit in that smaller process may
also reflect a changed initialization order. Never add these diagnostic
hits to the official numerator.

For the optional comparison pass supply `--comparison` followed by the
combined JAR path. The affected test classes are recompiled in a
temporary directory with [the existing challenge expectations](../validation/deviations/expectations.patch).
The [combined tree](review-groups.md#december-29-mirror-partners)
records 24 of the 26. The additional five are all Coordinates calls.
The pin omits a constructor and addition in cropSelection, and distances
in omittedPosition, compactDwar and mixedExtraction. The corrected
expectations exercise those paths. The two unentered calls on both
builds are sub in FlexibleFeatureTest.selfOverlap and weightedCenters.
Both use the ClCl fixture, which skips centering.

The three controls reject missing and unexpected tests, duplicate or
unsorted observations and the wrong owner. Separate examples ensure a
hit during another test or in one order alone earns no paired credit.
None of these measurements supplies review of the underlying behavior.
