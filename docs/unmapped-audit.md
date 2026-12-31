# Public signatures without a mapped test call

At `4392711`, 1,881 of 10,268 public methods and constructors on
`8b796f0e` had no test or runner call in the [static index](../inventory/test-api.json).
Of these, 448 ran indirectly or through an unindexed route. A further
1,285 had a counter with no hits. The remaining 148 had no method
counter. All remain in the [API denominator](scope.md).

## How to use the queues

After setup and inventory, run from the project root.

```sh
python3 scripts/project.py coverage-java
python3 scripts/test_unmapped_audit.py
python3 scripts/unmapped_audit.py
cp reports/local/unmapped-audit.json reports/local/first-unmapped.json
python3 scripts/unmapped_audit.py
cmp reports/local/first-unmapped.json reports/local/unmapped-audit.json
```

The [audit](../scripts/unmapped_audit.py) verifies the
[coverage receipt](dispatch.md), rebuilds the complete scope table
from the inventory, call index and execution hits, and checks public
declarations against the JAR. Each target retains its full JVM descriptor,
including the return type. The `queues` object partitions keys by area and
counter state. Within each queue the largest numbers of missed branch
outcomes come first. Missed instructions and then the signature break
ties. These counts measure test opportunities. They do not measure
scientific importance, severity or the likelihood of a defect.

For example, inspect the reaction queue and follow a path back to a test.

```python
import json
from pathlib import Path

report = json.loads(Path("reports/local/unmapped-audit.json").read_text())
for key in report["queues"]["reactions"].get("unentered", []):
    row = report["targets"][key]
    print(key, row["branches"]["missed"], row["via"])
    print(row["path"], row.get("rootTests", []))
```

The graph starts at public members with both an explicit test reference
and an execution hit. The two signals may come from different tests.
Follow exact owner, name and descriptor references through in-JAR code,
including private helpers. A breadth-first search chooses one shortest
path with ties settled by sorted roots and outgoing edges. Each step lists
the caller and invocation kind. The final invocation points at the target
unless the path ends in `ownerOnly`.

| Route in the report | No hit | Entered | No counter | Interpretation |
|---|---:|---:|---:|---|
| `symbolic` | 39 | 304 | 89 | Bytecode names the target |
| `constructor` | 227 | 121 | 5 | Construction of the declaring class suggests a fixture for an instance method |
| `unresolved` | 1,019 | 23 | 54 | Neither route found |
| Total | 1,285 | 448 | 148 | 1,881 signatures |

A path records instructions in a class file. No argument feasibility,
receiver selection or execution order is implied. This search does
not expand inherited targets, virtual dispatch, method handles,
reflection or calls from outside the JAR. The separate
[receiver study](receivers.md) examines runtime dispatch. The
[paired test study](method-panel.md) examines individual test windows.

Of the 148 with no counter, 132 were abstract, five native and eleven
implicit enum helpers. A missing source line is retained as null for
compiler-provided methods. Thirty-five unmapped signatures had a mapped
sibling with the same owner and name, including twelve with no hit.
The `mappedSiblings` list suggests neighboring tests. No coverage or
equivalence transfers between overloads.

## Chemistry priorities at the recorded snapshot

Of the 39 unentered targets with a symbolic path, 34 belonged to the
interface area. All five others were on restricted declaring types.
The following public operations reached those five in separate JVM
probes. Their results are diagnostic and do not change the snapshot.

1. **Reaction center permutations.** All 14 branches of the
   [veto test](../upstream/openchemlib/src/main/java/com/actelion/research/chem/reaction/mapping/ReactionCenterMapper.java#L310)
   were missed. Pair ethane and propane in all four orders, prepare CIP,
   give ReactionCenterMapper zeroed atom maps and forbid just atom 0
   against atom 0, leaving other rows null. Call completeAndScoreMapping.
   A matching pair must not receive the same nonzero label at position 0.
   The probe covered all 14 branches. Scores were zero for equal lengths
   and −2 otherwise. A single veto on unambiguous atoms may bypass the
   permutation loop entirely.
2. **Directed ring closure.** Eight branches of the
   [closure check](../upstream/openchemlib/src/main/java/com/actelion/research/chem/IsomericSmilesCreator.java#L1008)
   were missed. Parse `F/C=C1/CCCNC1` and `F/C=C1\CCCNC1`, export with
   IsomericSmilesCreator and parse again. The nitrogen breaks symmetry
   between the ring paths. Starting from `N1C/C(=C/F)CCC1` gives the
   second configuration. Reversing the slash before F gives the first.
   The four inputs covered five branches and preserved their identities.
   A round trip through one toolkit cannot independently verify E/Z.
3. **SMARTS ranges.** Use SMARTS mode with warning creation enabled.
   Contrast `[C;r3]` with `[C;r{3-5}]` and `[C;v{3-4}]`. The latter two
   produced warnings with the respective ranges. Both outcomes of
   [isRange](../upstream/openchemlib/src/main/java/com/actelion/research/chem/SmilesAtomParser.java#L853)
   and the range formatter were reached. Warning text alone cannot
   validate the resulting query semantics.
4. **Guanidine assignment.** The
   [length getter](../upstream/openchemlib/src/main/java/com/actelion/research/chem/io/pdb/calc/BondOrderCalculator.java#L590)
   has no branches. Use a planar carbon with three terminal nitrogens at
   120° intervals. One C–N distance is 1.29 Å and two are 1.39 Å. Start
   with three single bonds in Molecule3D. Calling calculateBondOrders
   assigned the double bond to the shorter distance in all three positions.

### High branch counts outside the five paths

* The [tautomer walker](../upstream/openchemlib/src/main/java/com/actelion/research/chem/io/pdb/calc/BondOrderCalculator.java#L1197)
  had a constructor path. Its scoring callback missed 38 branches.
  For a bent N–C–N fragment at 120° with C–N distances 1.29 and 1.37 Å,
  applying the same public calculation in both orders reached 16 scoring
  branches. The shorter bond was double. Contrast this with
  [RuleIncomingFragment.apply](../upstream/openchemlib/src/main/java/com/actelion/research/chem/reaction/mapping/ChemicalRule.java#L263).
  Its invocation is commented out on this pin. A constructor path alone
  does not justify a claim that a callback can run.
* The [meso membership matrix](../upstream/openchemlib/src/main/java/com/actelion/research/chem/CanonizerMesoHelper.java#L790)
  ran but missed 32 of 78 branch outcomes. Vary shared AND and OR
  membership inside and outside a meso fragment. Compare equivalent
  group renumberings against explicitly enumerated stereoisomer sets.
* The [singular value decomposition](../upstream/openchemlib/src/main/java/com/actelion/research/util/NumericalRecipes.java#L77)
  in support missed 104 branches. Probe tall matrices with known
  orthogonal columns and a rank-deficient control. Check reconstruction
  and orthogonality independently of column signs. Preserve the input
  before the call because the left singular vectors overwrite it.
* Check [standalone fragment evidence](parallel-fragments.md) before
  scheduling expensive worker tests in the main suite. Process limits
  and memory costs are part of the fixture decision.

## Reproducibility and controls

Sixteen observations across the four priority fixtures and the N–C–N
control matched on the pin and [combined tree](review-groups.md) at
`91a51bae`, each with Java assertions enabled and disabled. The matched
fields were map arrays and score, SMARTS warnings, three individual
guanidine bond orders, alkene output and round-trip identity, and
the two N–C–N bond orders. This comparison does not establish that
all returned chemical assignments are correct.

The two audits of the same coverage capture produced byte-identical
JSON. The scope table SHA-256 was
`966bf47649fda03aaaf9cf019d67afc5d187be044af5e69a43b78e2c23460cf9`.
The audit embeds the run receipt, so a new run may have a different
digest. A separate `javap -p -s -c` pass over 20 caller classes matched
all 58 distinct invocation edges of the 39 symbolic paths above. Match
each source method descriptor and its invocation opcode, owner, name
and descriptor. An omitted owner in javap output means the current class.

[Six tests](../scripts/test_unmapped_audit.py) cover descriptor and owner
mismatches, multiple roots, loops, ordering, constructor-only routes,
implicit enum signatures, damaged scope rows, changed visibility,
counter inconsistencies and duplicate declarations. None of these
diagnostics supplies scientific review or opens the Rust gate.

## Executable checks for the five routes

The [mapping test](../validation/java/src/test/java/ReactionMappingTest.java)
enumerates all 656 veto masks for ordered pairs of ethane and propane.
Enumerate injective assignments separately and maximize the number of
common bonds. For each feasible mask, verify the allowed assignments,
the labels on both sides and the penalty of two per unpaired bond.
An impossible mask must leave both maps clear and yield the failure
score. Unequal sizes characterize the fallback outside the documented
stoichiometric premise.

The [bond geometry tests](../validation/java/src/test/java/PdbBondGeometryTest.java)
include 360 guanidine cases. Compare three C–N radii at fixed nitrogen
substitution count. A 0.005 Å disadvantage changes the selected bond
when a methyl neighbour is replaced by phenyl. A 0.015 Å disadvantage
exceeds the 0.01 Å preference. Vary atom order, rigid placement and
explicit versus inferred connectivity. Verify the individual orders,
aromatic count, charge and hydrogen balance. In 72 formamidine cases
the shorter bond must be doubled at all three angles. These tests
exercise a geometry heuristic. They do not assign a unique resonance
form to an experimental structure.

The [SMILES tests](../validation/java/src/test/java/SmilesByteTest.java)
exercise 14 SMARTS intervals for ring size and valence. Compare warning
text and stored features against the single lower bound. This records
a lossy fallback. For 216 exocyclic alkene inputs vary the heteroatom,
arm length, traversal, closure number and both direction signs. At the
ring end the path reaching N, O or S first has higher priority. Check
E/Z and identity on input and output. The two emitted ring directions
have to agree because the closing edge is traversed inward. This last
check catches a [mutation](mutations.md#chemistry-routes) that survives
a same-library round trip.

The 3,229-test coverage pass moved eight targets into the entered
queue. All five symbolic chemistry routes ran, including 14 of 14
veto outcomes, both interval outcomes and five of eight ring closure
outcomes. The other three gains had constructor paths. The 34
remaining unentered symbolic targets were in the interface domain.
The totals were 456 indirect hits, 1,277 unentered and 148 without a
counter. Two audits on this coverage capture matched byte for byte.

Two audits of the 3,235-test capture agreed byte for byte. Nine
previously unentered signatures ran, with no losses. Three were
path predicates and scoring in BondOrderCalculator$2. Six set or
wrote CDX atom charge, radical and enhanced stereo group properties.
Of 1,879 signatures without explicit references, 465 ran indirectly,
1,266 had no entry and 148 lacked counters.

The two 3,253-test captures of the audit agreed on 1,845 signatures
without explicit references. There were 462 indirect entries, 1,235
unentered signatures and 148 without counters. The 34 new explicit
calls in [Base64TransportTest](mmp-images.md#base64-support-component)
cover 31 previously unentered signatures and three previously indirect
ones. The class resolver is still reached indirectly. All 35 public
Base64 signatures have a measured entry.
