# Public API evidence by area

Use `python3 scripts/project.py status` for a quick count. **Explicit**
means a mapped call in a test or reference runner. **Entered** means
a recorded execution, including indirect calls. **Both** is their
intersection. Each percentage uses all public methods and constructors,
so a small area and a large area contribute according to their sizes.
The summary checks the pin, inventory, call map, classification and
overlap bounds before reporting. It cannot establish scientific coverage
or independent acceptance.

Run `python3 scripts/project.py coverage-java` after setup and inventory.
The [summary](../reports/scope.json) includes the digest of
`reports/local/api-scope.jsonl`. Each of its 13,582 rows records the
public declaration ID, kind, dependency group and proposed review area.
The 10,268 method and constructor rows include test or runner entry points
that call the signature and a separate flag for measured execution.
Look up a signature in [the inventory](../inventory/generated.json) to
obtain its source, location, declaring type and modifiers.

## Interpreting the columns

- Explicit counts a signature named by a resolved test or runner call,
  including calls through local helpers. Static analysis can include
  untaken paths. No credit is transferred between overloads.
- Entered counts signatures with a covered method counter in the pinned
  JaCoCo run. Both counts their intersection. A hit on an implementation
  need not yield a hit on the interface. See [the exceptions](api.md).
- The last two columns cover all visibility levels in each selected
  class, including private methods. Two classes can share a source line.
  Branches add up to the totals in the JaCoCo report. Line totals count
  class and line pairs and can exceed a source-file count.

The [classifier](../scripts/scope.py) assigns an area by package and
outer class name. For example, search includes chemical spaces, and
coordinates includes transformations. Interface covers GUI, layout and
drag-and-drop code. Support includes utilities and contribution packages.
All groups remain in scope for review. A utility can affect chemical
results. Several domains share classes, including StereoMolecule in graph.
No classification here is an approved exclusion or an equivalence judgment.
Grouping by owner cannot replace case-level evidence of behavior.

## Dependency group review

The components section of the [scope report](../reports/scope.json) uses
the same declaration rows and measured entries. For every group with at
least one public method or constructor, require both a resolved call and
a JaCoCo hit on each such member before listing it in allCalledAndEntered.
The two signals can come from different tests. This is a guide to the
next review, without any claim of behavioral completeness.

Count each transitive prerequisite once even when several paths reach
it. Report how many lack the same overlap. Dependencies without public
callables still require review. Check the order, edges and declared
call counts against the inventory. Tests cover shared dependencies,
invalid order, cycles, missing or duplicate edges, stale counts and
field-only groups.

## Measured on the pinned build

<!-- table -->
| Area | Methods and constructors | Explicit | Entered | Both | Class lines | Branches |
|---|---:|---:|---:|---:|---:|---:|
| Coordinates | 657 | 507 | 601 | 500 | 8,082 / 9,525 | 4,630 / 5,867 |
| Depiction | 143 | 101 | 119 | 98 | 1,624 / 2,450 | 830 / 1,513 |
| Docking | 243 | 200 | 210 | 186 | 2,846 / 3,265 | 1,209 / 1,558 |
| Formats | 614 | 360 | 446 | 360 | 6,180 / 10,688 | 4,016 / 8,525 |
| Graph | 575 | 553 | 566 | 553 | 7,233 / 8,400 | 5,884 / 7,611 |
| Identity | 101 | 86 | 94 | 84 | 3,674 / 4,584 | 3,023 / 3,872 |
| Interface | 1,792 | 171 | 226 | 149 | 1,357 / 13,901 | 319 / 7,307 |
| Math | 2,015 | 478 | 500 | 478 | 3,966 / 18,603 | 2,014 / 9,863 |
| Mechanics | 289 | 283 | 265 | 261 | 2,816 / 2,919 | 1,922 / 2,233 |
| Models | 1,498 | 797 | 965 | 788 | 9,273 / 14,651 | 4,597 / 7,856 |
| Reactions | 292 | 202 | 244 | 202 | 4,380 / 8,574 | 2,950 / 6,922 |
| Search | 402 | 200 | 231 | 200 | 2,818 / 5,840 | 1,629 / 3,244 |
| Shape | 425 | 210 | 329 | 195 | 2,714 / 3,389 | 829 / 1,133 |
| Support | 1,222 | 498 | 578 | 498 | 3,725 / 10,015 | 1,431 / 4,396 |

Two earlier coverage runs differed by two mechanics lines and two
branches. Public entries and assertions
were identical. AbstractForceField checks a 20 ms listener timer during
minimization. A separate test of the constrained methane minimum with
notifications suppressed covered 154 lines and 69 branches in that class.
Simulating both timer outcomes covered 156 lines and 71 branches.
Both passed. This reproduces the size of the variation. The earlier raw
XML was overwritten, so its precise line attribution remains uncertain.

The [notification tests](force-field-events.md) now exercise both timer
paths on every run. They leave the default interval of production instances
unchanged. Continue to compare the raw counters across environments.

At [02a6b78](https://github.com/ManuelSe/ocl-rs/actions/runs/50684539638)
the two extra lines and branches were attributed to AbstractForceField
in the downloaded class metrics. After the deterministic callback tests,
the [a88a891 Java check](https://github.com/ManuelSe/ocl-rs/actions/runs/50684902099)
reproduced the complete local metrics, scope, reach, API records,
unentered signatures, JUnit inventory, both mutation reports and both
corpus summaries byte for byte. The separate differential job encountered
HTTP 429 during setup on its first attempt.

The failed differential job passed on a rerun of the same commit.
The [bootstrap downloader](../scripts/maven.py) now makes at most four
attempts for HTTP 429, 502, 503 or 504. Delays start at 5, 10 and 20
seconds, extended for numeric Retry-After values up to 120 seconds.
A longer or unrecognized delay stops the run. The first three attempts use Maven Central. The fourth uses the Apache distribution archive after persistent throttling. The pinned version and SHA-512
check are unchanged. A separate local HTTP server returned 429 and
then either a damaged file or the pinned archive. Only the verified
archive was installed. A second setup reused it without another request.
The [offline controls](../scripts/test_maven.py) run under verify.
This covers the Maven binary download in this repository. Dependency
requests made by Maven itself use its own settings.

## Full JaCoCo comparison on December 26

For the [525-test run](https://github.com/ManuelSe/ocl-rs/actions/runs/52003016135)
the downloaded and local XML agreed across 1,235 class elements and
116,738 source-line records. The XML includes classes beyond the
selected dashboard rows. Compare class elements by binary name and
match source lines by package, file and line number. Compare all four
covered and missed instruction and branch counts. Session labels and
timestamps are specific to a run.

As a sensitivity check the [523-test run](https://github.com/ManuelSe/ocl-rs/actions/runs/52002247617)
gave eight different class elements. Adding the two node storage tests
entered 250 more lines and covered 77 more branches. No line lost an
instruction or branch hit. The changed lines occurred in PPNode (133),
MolDistHistViz (96), PPNodeViz (11), ConstantsFlexophoreGenerator (5),
ArrayUtilsCalc (4) and InteractionAtomTypeCalculator (1).
