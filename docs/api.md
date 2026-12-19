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
