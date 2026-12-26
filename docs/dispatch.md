# Explicit Java targets without a covered method counter

[dispatch.py](../scripts/dispatch.py) reviews the difference between the
explicit and both columns of the [API report](scope.md). Run it from
the repository root after a successful `python3 scripts/project.py coverage-java`.

```bash
python3 scripts/dispatch.py > reports/local/dispatch.json
python3 - <<'PY'
import json
from pathlib import Path
report = json.loads(Path("reports/local/dispatch.json").read_text())
print(report["summary"])
for key, row in report["targets"].items():
    if key.endswith("AbstractScoringEngine#updateState()V"):
        print(json.dumps(row, indent=2))
PY
```

The script writes JSON to stdout. It uses the existing JDK and ASM 9.7.1
from the validation classpath. It checks the pin, build and JAR against
the coverage receipt, verifies the ASM dependency digest and checks
`api-scope.jsonl`, `jacoco.xml` and `unentered.json` against the recorded
hashes. It also checks that every callable's scope flag agrees with the
XML and that the missing list agrees exactly. The output includes the
receipt to identify the snapshot. Rebuild coverage after changing tests.
This diagnostic changes no coverage counts or validation gates.

## Observed split

On pin `8b796f0e9e24d0e216baf42419806ed62f863ccf`, 22 explicitly
referenced signatures lacked a positive JaCoCo method counter. Eighteen
are abstract interface methods and one is an abstract class method. The
other three require separate interpretation.

- [ShapeAlignmentAuditTest](../validation/java/src/test/java/ShapeAlignmentAuditTest.java)
  iterates `SimilarityMode.values()` in `centeredGaussianControl`.
  The enum has the compiler-generated method in bytecode. The XML has
  no method counter for it.
- [ProbeScoreAuditTest](../validation/java/src/test/java/ProbeScoreAuditTest.java)
  iterates `IPharmacophorePoint.Functionality.values()` in `probeSwitches`.
  A separate `javap` check confirms the generated method in the pinned
  JAR. It also lacks an XML method counter.
- [FlexibleSearchAuditTest](../validation/java/src/test/java/FlexibleSearchAuditTest.java)
  explicitly requires a NullPointerException from `source::clone` and
  from the copy constructor. The concrete `EvaluableFlexibleOverlap.clone()`
  has a method counter with zero covered. The exception from the nested
  constructor interrupts the single return expression. A zero counter
  alone cannot distinguish this case from a method never called.
  See [alignmentshape-006](flexible-search-audit.md).

For each abstract declaration the table counts compatible concrete
receiver types, distinct candidate implementation bodies, and the bodies
with a positive method counter anywhere in the run. The last two columns
count hit bodies with additional static evidence. **Named** means that a
test or runner root names both the abstract declaration and the exact body.
**Constructed** means that a root names the declaration and a constructor
of a compatible receiver for that body. Both include calls via local
helpers. Neither establishes that the receiver reached that call site.

| Declaring type | Signatures | Receiver pairs | Bodies | Hit | Named | Constructed |
|---|---:|---:|---:|---:|---:|---:|
| Transformation | 3 | 12 | 12 | 12 | 5 | 9 |
| DescriptorHandler | 3 | 48 | 40 | 16 | 4 | 4 |
| ISimilarityCalculator | 1 | 17 | 16 | 8 | 2 | 2 |
| AbstractScoringEngine | 1 | 2 | 2 | 1 | 0 | 1 |
| EnergyTerm | 3 | 27 | 27 | 27 | 3 | 7 |
| Searchable | 2 | 24 | 24 | 24 | 0 | 0 |
| IPharmacophorePoint | 5 | 35 | 35 | 15 | 3 | 3 |
| PotentialEnergyTerm | 1 | 12 | 12 | 8 | 0 | 0 |
| Total | 19 | 177 | 168 | 111 | 17 | 26 |

All 168 candidate bodies had method counters. Each of the 19 abstract
declarations had at least one candidate with a hit. Of the 111 hit bodies,
19 were located through compiler-generated bridges. The named and
constructed columns overlap and should not be added.

## How to read the mapping

- The original static roots come from [Evidence.java](../validation/java/src/main/java/Evidence.java).
  The script reads class hierarchy and access flags directly from the
  JAR using ASM. The receiver universe is limited to concrete classes
  in that JAR with a visible type path to the declaration. This includes
  nested and anonymous types. It excludes test-local classes, external
  implementations and runtime proxies.
- For each receiver, walk the superclass chain for an exact public JVM
  name and descriptor, including the return type. A concrete method
  inherited from an abstract class counts once per distinct body. For a
  bridge follow a unique same-name virtual or interface call on a type
  compatible with the receiver and repeat lookup from the receiver.
  This rule approximates standard compiler forwarding without proving
  data flow. Unsupported defaults, missing bodies and ambiguous or cyclic
  bridge paths stay unresolved. All 177 observed pairs resolved.
- `receivers` lists compatible types for a body and its `bridges` path.
  `counter` records whether the body appears with a method counter.
  `entered` records whether that counter was positive. `common_roots`
  and `constructor_roots` list the two static overlaps, including for
  candidates with zero hits.

Three cases illustrate the limits of these data.

1. The erased `DescriptorHandler.createDescriptor(Object)` call can
   pass through a bridge to `DescriptorHandlerLongCFP.createDescriptor(StereoMolecule)`
   returning a long array. [DescriptorAuditTest](../validation/java/src/test/java/DescriptorAuditTest.java)
   names both signatures and the constructor in
   `molecularTraversalAndStereoControls`. A covered typed method alone
   cannot say which route supplied its input.
2. [MmffPanelTest](../validation/java/src/test/java/MmffPanelTest.java)
   passes tables from `Tables` to a helper accepting `Searchable`.
   The interface targets have no shared constructor roots, even though
   all 24 compatible bodies have positive counters. The table fields
   explain why direct constructor references are unnecessary.
3. [DockRankingAuditTest](../validation/java/src/test/java/DockRankingAuditTest.java)
   uses one helper with branches constructing ChemPLP and IdoScore.
   Both roots can therefore name both constructors. Reading the boolean
   arguments distinguishes the ChemPLP control from the IdoScore exception
   test. Only ChemPLP has a positive `updateState()` counter.
   See [docking-001 and related checks](dock-ranking.md).

Each invocation runs synthetic controls for overloading, unrelated
same-signature methods, inherited generic bridges, a subclass override,
ambiguous forwarding, a missing external base, distinct test roots and
the distinction between absent and zero counters. No runtime call graph,
per-test hit attribution or scientific correctness is inferred.

## Reproduction checks

Two runs against the same coverage receipt produced byte-identical JSON.
At coverage scope digest
`69efa5832e887303395aaf02ff0032e360fee406374ca413480d45c59ed4d178`
(SHA-256 of `api-scope.jsonl`), the 21 targets and their root lists were
cross-checked against `inventory/test-api.json` and the abstract flags
against `inventory/generated.json`. A separate `javap -c` inspection
confirmed the LongCFP bridge casts to StereoMolecule before calling the
typed method. Replacing the recorded digest for each of the three input
reports individually in memory caused all three comparisons to fail.
The complete receipt can change on a new run, including when session
metadata in the JaCoCo XML changes.


The 513-test run repeated the static cross-check for all 22 targets.
The additional entered implementation was AngleConstraint.getFGValue.
Its counter does not identify a particular call through the interface.
