# Counts and labels in fragment statistics

## complexity-001

`SummaryFragments` sorts the supplied mutable list by number of bonds.
The tag `SumUniqueFragmentsUntilMaxFrags`, the inclusive area endpoint
and the getter refer to a total through the first maximum. No
record-high-only statistic is documented. The current implementation
only adds sizes where a new maximum is reached. The September 2018
import already has this conditional increment. The class is identical
on the pin, 2026.12.2 and 4a80692d.

For a path with single bonds, count consecutive strings of k + 1 atoms
up to reversal. Each connected k-edge subgraph is one such window.
There are no stereochemical, isotope, charge or query labels.
For CCCCNNC the single-edge types are CC, CN and NN. The two-edge
paths are CCC, CCN, CNN and NNC, the last two representing the same
graph. The three-edge paths CCCC, CCCN, CCNN and CNNC are distinct.
The independent expectation through the first maximum is 3 + 3 + 4.

| Chain | Counts by increasing size | Peak, original → proposed | Total, original → proposed |
|---|---|---|---|
| CCCCNNC or CNNCCCC | 3 3 4 3 2 1 | 3 → 3 | 7 → 10 |
| CCCCCCC | 1 1 1 1 1 1 | −1 → 1 | 0 → 1 |
| CCCCO | 2 2 2 1 | 1 → 1 | 2 → 2 |

The same counts were observed with
`new ExhaustiveFragmentsStatistics(128, 1, 100000)` and
`create(mol, path.length()-1)` for all four paths on each original,
the isolated correction and the combined build. This optional check used
a 3 GiB JVM because the internal set is sized for 200 million entries.
Routine tests supply the independently enumerated counts.

The proposal saves a running total at each new maximum and compares
counts directly. A count of one now qualifies. Earlier ties keep their
priority. Empty lists, the int return type and its overflow limitations
remain unchanged. `MolecularComplexityCalculator` reads the score.
No direct caller of the sum getter was found. For CCCCNNC the maximum
three-point slope is ln(4/3)/2, and the trapezoids contribute ln(ln 3)
and ln(ln(12)/2). The ratio at the peak is 1/2. The absolute tolerance
of 1e-15 allows for rounding of logs, mean subtractions and products on
these short paths.

### Reproduce the broader check

Set JAR to the unmodified library. Replace it with the proposal and
change the last argument to `corrected` for comparison.

```sh
java -Xmx512m -cp "$JAR" validation/differential/FragmentCensus.java original > reports/local/fragment-census.tsv
```

[FragmentCensus](../validation/differential/FragmentCensus.java)
checks all 8,176 C/N strings of length 4 through 12. These are graph
tests with no assumption about chemical stability. Counts are supplied
in reproducibly shuffled order. The independent total is a prefix sum
through the first index of the largest value. Output columns are path,
score, slope, size at maximum slope and nonsymmetric ratio. The last
three columns were identical across builds. The score changed from
negative to positive zero for the 18 constant paths. An initial recount
mistook the number of changes for the number of negative zeros. Another
32 scores are negative zero on both builds. The area is zero and every
centered three-point slope is negative. The recount now checks this
from the counts. The three originals had 3,036 incorrect totals and 18
incorrect peak sizes. The isolated and combined corrections had zero.

| Builds | Output SHA-256 |
|---|---|
| Pin, release and snapshot | 43fab5daaacf0b599d001fe25c8931f182c1487a136739e9404bfe369de84a74 |
| Isolated and combined | deb24233ab6b33b553798d4d99f79e0d33954ca100f338e06de5a34fe3bb9948 |

## complexity-002

`ModelExhaustiveStatistics.toString(result)` supplies the table also
printed by `ResultFragmentsStatistic.toString()`. It prints five values
beneath seven headings. The producer divides fragment bond count by
molecular bond count. The last column uses the natural logarithm
because `ObjectiveExhaustiveStatistics.BASE_LOG` is e. The proposed
change labels columns four and five accordingly. Matching the old
header text will no longer work. No in-tree reader of these headings
was found.

For CCCO the three one-bond windows have two distinct types, so the
last two values are 0.333 and 0.693. The two-bond windows are CCC
and CCO. The three-bond window is unique. `FragmentReportTest`
checks the formatted rows, totals and differences of successive
log counts byte for byte, independently of the heading. The XML
control checks four-place bond ratios, identity and order, an edited
row and rejection of a fractional object count. Each original fails
only the corrected header test in this class. Neither draft changes
the XML representation.
