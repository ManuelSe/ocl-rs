# Java Reference Validation 1.0 · 2026-12-19

**Rust CLOSED.** First workstream matrix exercised. Two cache discrepancies
await disposition. No computational component has complete sign-off.

| Workstream | Executable evidence | Remaining risk |
|---|---|---|
| [Graph and mutation](graph.md) | 13 tests, 256 chain states, 255 edits, fresh comparisons | graph-001 and graph-002, other setters and overloads |
| [Hydrogen and helpers](hydrogen.md) | 9 tests, 144 atom and edge orderings | More complex queries and isotope-dependent stereo |
| [Rings and aromaticity](state-traces.md) | 22 cycle sizes, fused, bridged, spiro, macrocyclic, charged and heteroaromatic examples | Alternative aromatic systems, metal cycles |
| [Stereo and identity](stereo.md) | 8 stereo tests including 48 tetrahedral traversals, allene, meso, E/Z, ESR and coordinate recovery | Absolute axial assignment, atropisomers, higher-order CIP ties and 3D |
| [Canonical labellings](state-traces.md) | 1 exhaustive hexane orbit test, 3,600 permutations, 1,290 labelled trees, 5 identities | No exhaustive bond ordering or extrapolation to other formulae |
| Robustness | 4 ring and robustness tests together, 32 parser lengths, 100 independent concurrent calls | No shared-mutation safety claim or large fuzz corpus |
| I/O and identity | SMILES, IDCode and coordinate probes | MOL/SDF, query and reaction formats pending |
| Search, reactions, descriptors and prediction | No dedicated suite | Unvalidated |
| PheSA, conformers, force fields, docking and depiction | No dedicated suite | Unvalidated, including historical issue 183 |

The 43 JUnit methods include eight Bootstrap tests. Additional shared data
comprise 36 pilot cases and 52 state sequences with 78 frames. The suites
overlap. Keep 18 pilot facts, 92 state assertions and 29 identity relations
distinct from provisional Java observations. All 18 output and predicate
controls detected their changes. [Six targeted source mutants](../reports/graph-mutations.json)
were caught by predeclared predicates for charge, isotope, mapping, atom CIP,
bond CIP and cycle size. This is a selected set, with no global mutation score.

## Static and measured coverage

[Explicit calls](../inventory/test-api.json) reach 110 of 13,582 public entries,
leaving 13,472 without explicit calls. The overall denominator includes public
types, fields and deferred UI. [Inventory](../inventory/coverage.md) includes
911 files, 22,178 declarations, 85 resources, 748 dependency groups, two
partial groups and no exclusions. Review the 61 unmatched non-public constructors,
1,342 compiled-only entries, 45 potential dynamic expressions and 28 unlinked assets.

| Top-level class | Explicit calls / public methods and constructors | Executed lines | Executed branches |
|---|---:|---:|---:|
| Molecule | 58 / 210 | 664 / 1667 | 412 / 1417 |
| ExtendedMolecule | 30 / 113 | 755 / 1911 | 651 / 2043 |
| StereoMolecule | 12 / 24 | 84 / 238 | 55 / 230 |
| Canonizer | 4 / 31 | 1478 / 2388 | 1205 / 2220 |
| SmilesParser | 2 / 18 | 388 / 820 | 350 / 814 |
| RingCollection | 0 / 26 | 315 / 435 | 250 / 400 |
| IDCodeParser | 2 / 3 | 11 / 14 | none |
| IDCodeParserWithoutCoordinateInvention | 2 / 30 | 270 / 1231 | 164 / 820 |

[JaCoCo 0.8.13 snapshot](../reports/graph-coverage.json) measures JUnit plus
StateTrace, including internally invoked paths and private methods. Separate
pilot CLI runs and nested classes are outside these rows. Regenerate with
coverage-java. Raw XML stays in reports/local. Branch coverage is a diagnostic
and may vary across builds. It does not certify scientific behaviour.
