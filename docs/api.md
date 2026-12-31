# API mapping guide

Join inventory/components.json pilot.python keys to generated.json api keys.
Use binary owner, #, JVM member and descriptor to distinguish overloads. Follow
source and line to the pinned file. Resolve inherited members through their
declaring type. Preserve class case, including SSSearcher. Tokenize IDCode as
idcode, CIP as cip, SMILES as smiles and SDF as sdf. Reject name collisions.
Use explicit type suffixes when typed arguments and keyword options cannot
resolve overloads. Record nullability, defaults, mutation, preconditions,
unit and error translations before generating signatures and stubs.

| Java | Planned direct | Planned convenience |
|---|---|---|
| SmilesParser.parseMolecule(String) | parse_molecule, nullable | StereoMolecule.from_smiles raises ParseError |
| StereoMolecule.getIDCode() | get_idcode | idcode property |
| ExtendedMolecule.getAtoms() | get_atoms after neighbour preparation | exclude plain H |
| Molecule.getAllAtoms() | get_all_atoms | include retained H |
| Molecule.getAtomicNo(int) | get_atomic_no | atom view invalidated by edits |
| StereoMolecule.ensureHelperArrays(int) | ensure_helper_arrays | prepare automatically only where documented |

These names are design commitments. No bindings exist.

## Molecular state and identity

[Resolved test calls](../inventory/test-api.json) provide the exact overloads,
including both addBond variants, copy constructors, mapping flags and coordinate
decode choices. The 11 curated names remain the only proposed Python names.
Map inherited availability via the declaring class. In particular validate()
on StereoMolecule adds checks to the base implementation. A cache-refresh
convenience method would need explicit review in view of graph-001 and graph-002.
Record flags and nullable returns before defining any convenience contract.

## Cross-domain coverage

The [signature join](../reports/reach.json) counts public methods and
constructors separately from types, fields and enum values. Names include
erased JVM descriptors. In the earlier 21-target audit, eighteen explicit targets belonged to interfaces
DescriptorHandler, ISimilarityCalculator, PotentialEnergyTerm, EnergyTerm, Searchable, Transformation
and IPharmacophorePoint. Calls execute
implementations and give no JaCoCo entry for those declarations. A nineteenth target,
SimilarityMode.values(), is compiler-generated and has no reported entry.
The twentieth, EvaluableFlexibleOverlap.clone(), throws inside the copy
constructor on the pin before JaCoCo records a successful return. See the
[copy check](flexible-search-audit.md). The twenty-first target is
AbstractScoringEngine.updateState(). Its implementations are checked in
the [docking panel](dock-ranking.md). The abstract declaration has no body.
The two-argument DockingEngine constructor rejects receptors lacking
explicit hydrogens. The default search test also exercises it successfully. A
transitive runtime hit alone establishes neither input scope nor assertions.
Use reports/local/unentered.json after coverage-java to select review targets.

The named workstreams exercise both file format constructors, match and
count flags, mapped reactions, model failure conventions, raw energy terms,
conformer seeds, shape and rigid-pose scores, and headless rendering.
See the [dashboard](dashboard.md) for boundaries. Python names, ownership,
overload grouping and failure contracts outside the pilot are pending.

Current [measured coverage](../reports/reach.json) spans 8,623 of 10,268
public methods and constructors. Of 8564 explicit targets, 8224 were entered.
The [RXN tests](reaction-files.md) exercise both ignoreIdCode settings.
A true parse result alone cannot establish completeness. The
[conformer tests](ensembles.md) record seed, strategy and explicit hydrogen
order, and distinguish a null return at exhaustion from a populated frame.

The new signatures include the integer vector string and byte decoders,
the mutable correction factor and thread copies. Treat the SMARTS writer
mode as a bit mask. Keep atom maps distinct from array offsets. For
fixed-pose scoring, getFGValue adds to a caller-supplied gradient with
three entries per ligand atom. Test the scalar and gradient separately.

For KabschAlignment the mapping selects coordinate pairs. A fit transforms
the moving array in place. Quaternion multiplication may alias its operand.
PDB extraction distinguishes shared atoms from named alternate locations.
Keep prediction details associated with the invocation and distinguish
a cancelled result from an ordinary negative score.

The [513-test dispatch audit](dispatch.md) found possible entered implementations
for 19 of the 22 targets at that point. These are candidates for inspection. A method
counter alone cannot identify the calling test or the receiver.


## Gap breakdown at 2,012 tests

For the 2,012-test run, join all 4,680 unentered method and constructor
IDs in `api-scope.jsonl` to the JaCoCo XML by binary class, name and
descriptor. Of these, 4,208 have a METHOD counter with zero hits. Of
the other 472, the source inventory identifies 427 abstract declarations,
40 generated enum values or valueOf methods and five native methods in
NativeClipboardAccessor. All remain in scope.

The 100 explicitly mapped targets without a hit comprise 79 abstract
declarations, 16 generated enum methods and five bodies with zero
measured hits. The [dispatch analysis](dispatch.md) found at least
one entered implementation candidate for each of the 79 abstract
declarations. For the five remaining bodies, inspect the test paths.

* Molecule3dClearTest.clearAndExtract stops recursive clear with a guard
  on the pin, including the call through StructureCalculator.extractFragment.
* FlexibleSearchAuditTest.evaluatorCopyDiscrepancy expects a constructor
  exception during EvaluableFlexibleOverlap.clone.
* PharmacophoreVectorTest calls AliphaticPoint.getDirectionality and
  ChargePoint.copyPharmacophorePoint directly in the corrected branches.

Static attribution and a recorded METHOD hit answer different questions.
The [graph and identity fixture](graph-identity-gaps.md) illustrates how
to check separate execution paths without inflating the main run.
