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
| Coordinates | 657 | 639 | 642 | 628 | 8,542 / 9,525 | 4,887 / 5,867 |
| Depiction | 143 | 143 | 135 | 135 | 1,927 / 2,450 | 1,076 / 1,513 |
| Docking | 243 | 236 | 222 | 215 | 2,947 / 3,265 | 1,251 / 1,558 |
| Formats | 614 | 532 | 584 | 524 | 8,303 / 10,688 | 5,387 / 8,525 |
| Graph | 575 | 567 | 572 | 564 | 7,458 / 8,400 | 6,128 / 7,611 |
| Identity | 101 | 86 | 94 | 84 | 3,788 / 4,584 | 3,152 / 3,872 |
| Interface | 1,792 | 710 | 711 | 629 | 5,454 / 13,901 | 2,084 / 7,307 |
| Math | 2,015 | 1,794 | 1,816 | 1,714 | 15,595 / 18,603 | 7,644 / 9,863 |
| Mechanics | 289 | 286 | 265 | 262 | 2,853 / 2,919 | 2,003 / 2,233 |
| Models | 1,498 | 1,409 | 1,410 | 1,365 | 13,329 / 14,651 | 6,452 / 7,856 |
| Reactions | 292 | 249 | 273 | 235 | 5,782 / 8,574 | 3,824 / 6,922 |
| Search | 402 | 330 | 355 | 319 | 5,141 / 5,840 | 2,742 / 3,244 |
| Shape | 425 | 423 | 401 | 401 | 3,246 / 3,389 | 952 / 1,133 |
| Support | 1,222 | 1,019 | 1,068 | 1,011 | 7,649 / 10,015 | 3,052 / 4,396 |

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

## Public members of nonpublic types

Each callable in the local table has a `declaringType` classification.
The summary groups counts under `declaringTypes`. Public declarations
stay in the denominator in all three groups.

* `publicChain` includes 9,773 members on public types with public enclosing
  types. See the parameter analysis below. Receiver construction still needs review.
* `inheritedByPublic` includes six methods on a nonpublic type listed as
  inherited by a public type. All six are on ChemDrawCDX.CDXNode. The
  [CDX panel](cdx-export.md) calls four through CDXReactionStep. The property
  overload of add and the visitor walk are exercised indirectly. The method
  signatures themselves refer to private types.
* `restrictedChain` includes 489 public members without either route in the
  inventory, including local and anonymous implementations. Exercise these
  through callers or package-level fixtures where appropriate. No exclusion
  or equivalence has been inferred.

The split was checked against the JAR with ASM 9.7.1. For each source type,
use the nested class's own InnerClasses entry for access flags and enclosing
class, falling back to the class header for a top-level declaration. Local
and anonymous classes give no public path. All 10,268 decisions about the
public chain agreed with the source traversal at this pin. The source check
uses dollar-separated binary names. Top-level names containing a literal
dollar need review on future pins. A declaring class can appear under
multiple routes, so owner counts are not additive.

## Parameter and result types

The `signatures` block in the [scope report](../reports/scope.json) counts
methods and constructors whose erased parameter or result types include
an OCL type without a public enclosing chain. Array entries use the element
type. Each side counts a method once regardless of repeated arguments.
The last column counts members with a Java, JavaFX, W3C or XML type on
either side. These external types have no OCL visibility classification.

| Declaring type | Restricted parameter | Restricted return | Either | External |
|---|---:|---:|---:|---:|
| Public chain | 2 | 3 | 5 | 2,966 |
| Inherited by a public type | 3 | 0 | 3 | 2 |
| Restricted chain | 40 | 14 | 53 | 163 |

For an independent check, read the JAR with ASM 9.7.1. Match each source
callable by binary owner, method name and descriptor. Use
`Type.getArgumentTypes` and `Type.getReturnType`, strip array dimensions
and compare the distinct object names on each side against the enclosing
class check above. All 10,268 matched, including constructors. Generic
arguments, declared exceptions, modules and receiver construction are
outside this check.

A separate client package compiled the following method using
`javac --release 8 -proc:none` and the pilot classpath. Import
`CommonSubGraphHelper` from `com.actelion.research.chem.reaction`,
`RootAtomPairSource` from its `mapping` subpackage, `RegressionTree` from
`smile.regression` and `ChemDrawCDX` from
`com.actelion.research.gui.clipboard.external`.

```java
void invoke(RootAtomPairSource pairs, RegressionTree tree, ChemDrawCDX writer,
            ChemDrawCDX.CDXReactionStep step, java.io.DataOutput out) throws Exception {
    Object x = CommonSubGraphHelper.getMCS(null, null, null);
    Object y = pairs.nextPair();
    Object z = tree.getRoot();
    writer.dump(step);
    writer.write(out, step);
}
```

This is a compilation probe only. The null arguments exercise overload
resolution. Four separate attempts to declare a field using
`CommonSubGraphHelper.Result`, `RootAtomPair` in the mapping package,
`RegressionTree.Node` or `ChemDrawCDX.CDXNode` were rejected for access.
All five methods remain in scope. [PublicSignatureTest](../validation/java/src/test/java/PublicSignatureTest.java)
and [CdxExportTest](../validation/java/src/test/java/CdxExportTest.java)
exercise them through public entry points.

* The largest common connected fragment of CCCO and CCCOC has four
  atoms. The other candidates have only two or three atoms. Moving the
  two winning molecules independently must move both reported indices.
  An empty reaction has no winner.
* An isolated carbon has no unmapped neighbour to grow a root pair.
  Check that skipping the pair leaves both map arrays clear. Methanol
  supplies a bonded control.
* Two constant response groups separated at the middle of a single
  feature admit a two-leaf tree with zero training error. Rotating rows
  and their labels together preserves every prediction. One permitted
  leaf is rejected by this training API.
* The CDX traversal prints parent and child headers followed by two end
  markers. Compare the complete stream, preserving embedded line breaks.
  Independent binary checks of the write path remain in the CDX panel.
