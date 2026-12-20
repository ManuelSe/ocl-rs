# Java Reference Validation 1.0 · 2026-12-20

**Rust CLOSED.** 37 [pinned discrepancies](../validation/deviations/open.json) await review. No computational component has complete sign-off.

| Workstream | Executable evidence | Remaining risk |
|---|---|---|
| [Graph and mutation](graph.md) | 13 tests, 256 chain states, 255 edits, fresh comparisons | graph-001 and graph-002, other setters and overloads |
| [Hydrogen and helpers](hydrogen.md) | 9 tests, 144 atom and edge orderings | More complex queries and isotope-dependent stereo |
| [Rings and aromaticity](state-traces.md) | 22 cycle sizes, fused, bridged, spiro, macrocyclic, charged and heteroaromatic examples | Alternative aromatic systems, metal cycles |
| [Stereo and identity](stereo.md) | 8 stereo tests including 48 tetrahedral traversals, allene, meso, E/Z, ESR and coordinate recovery | Higher-order CIP ties and stereogenic ligands |
| [Axial stereo and CIP](axial.md) | 7 tests including hindered biphenyl and branch swaps | axial-001, pseudoasymmetric centers |
| [Reaction files](reaction-files.md) | 5 tests including two RXN versions and RD data | rxn-001, query reactions, catalysts |
| [MMFF94 parameters](parameters.md) | 6 tests, 9,900 lookup keys in both directions and 72 atoms compared to RDKit | Three unreachable rows and parameter provenance |
| [Seeded ensembles](ensembles.md) | 3 tests plus 4,096 proposals and 104 streams replayed twice | Final populations, energy ranking and macrocycles |
| [MOL queries and labels](io-audit.md) | 6 tests for H counts, atom lists, label ownership | io-001 through io-003 |
| [Reaction operations](reaction-audit.md) | 6 tests for mapping edits, ligand permutations, participant boundaries | reaction-002 through reaction-004 |
| [MMFF and PheSA](model-audit.md) | 6 tests for restraint derivatives, offsets and thread copies | force-001, force-002, shape-003 |
| [Mapped SMILES and SMARTS](smiles-audit.md) | 11 tests including isotope, stereo, query and match controls | smiles-001 through smiles-003, recursive queries |
| [Descriptor encodings](descriptor-audit.md) | 10 tests for counts, copies, codecs and fingerprint collisions | descriptor-001 through descriptor-003 |
| [Docking terms](interaction-audit.md) | 7 tests including finite differences and simultaneous angle and distance changes | interaction-001 and interaction-002, pose rankings |
| [Alignment](alignment-audit.md) | 9 tests for rigid fits, rotations, symmetry and assignments | alignment-001 through alignment-003 |
| [Property models](prediction-audit.md) | 9 tests for fragment contributions, scores and geometric limits | prediction-001 and prediction-002 |
| [PDB assembly](pdb-audit.md) | 18 tests including alternate sites, disulfides, peptide links and ligand-only inputs | pdb-001 through pdb-004 |
| [Matrix reductions](matrix-audit.md) | 4 tests for maxima and subset means | matrix-001 and matrix-002 |
| [Canonical labellings](state-traces.md) | 1 exhaustive hexane orbit test, 3,600 permutations, 1,290 labelled trees, 5 identities | No exhaustive bond ordering or extrapolation to other formulae |
| Robustness | 4 ring and robustness tests together, 32 parser lengths, 100 independent concurrent calls | No shared-mutation safety claim or large fuzz corpus |
| [File formats](formats.md) | 7 tests including V2000, V3000, SDF, ESR, second-sphere CIP and signed 3D | Query CTAB and other stereo collections |
| [Search and reactions](search.md) | 8 tests, match counts, exclusions, mapping and transformation | search-001, reaction-001, multi-reactant stereo |
| [Descriptors and prediction](numerical.md) | 3 tests, FFP512 packing, key predicates, model increments | Experimental accuracy and training domain |
| [PheSA and receptor image](shape.md) | 7 tests, Gaussian integrals, donor direction, cage control | shape-001 and shape-002, flexible alignment |
| [Conformers and MMFF94](numerical.md) | 3 tests, historical BCP replay, all seven term families | Broader parameters, distributions and geometric thresholds |
| [Docking](docking.md) | 3 tests, pair scores, PLP derivatives and RMSD | Stochastic search, ranking and enrichment |
| [Depiction](depiction.md) | 5 tests, SVG and headless raster | depiction-001, pinned font image review |
| [Corpus comparisons](chains.md) | 265,719 synthetic inputs and 4,999 NCI records | Eight sanitization differences classified, no release holdout |

The 186 JUnit methods include eight Bootstrap tests. Additional shared data
comprise 36 pilot cases and 52 state sequences with 78 frames. The suites
overlap. Keep 18 pilot facts, 92 state assertions and 29 identity relations
distinct from provisional Java observations. All 18 output and predicate
controls detected their changes. [Six targeted source mutants](../reports/graph-mutations.json)
were caught by predeclared predicates for charge, isotope, mapping, atom CIP,
bond CIP and cycle size. This is a selected set, with no global mutation score.


[Nineteen domain mutants](../reports/domain-mutations.json) cover torsion,
charge, gradients, scores, fingerprints, reaction semantics, isotope
retention, depiction, axial eligibility, RMSD, sphere counts and molecular
properties. Each [targeted check](mutations.md) requires a passing
unmodified witness and the intended assertion failure in a separate JVM.
The [domain benchmarks](domain-benchmarks.md) exercise carbonyl search,
FFP512 and rigid fits with one and two workers.

## Static and measured coverage

[Explicit calls](../inventory/test-api.json) reach 531 of 13,582 public
declarations, leaving 13,051 without explicit calls. The denominator includes
types, fields and deferred UI. [Inventory](../inventory/coverage.md) includes
911 files, 22,178 declarations, 85 resources, 748 dependency groups, 77
partial groups and no exclusions. Review 61 unmatched constructors,
1,342 compiled-only entries, 45 potential dynamic expressions and 28 unlinked assets.

Of 10,268 public methods and constructors, [1,443 were entered](../reports/reach.json)
(14.1%), 531 were explicitly called (5.2%) and 519 were both entered and explicitly called. 12 interface targets
are explained in [API coverage](api.md). No inference of scientific acceptance
is made from internal execution.

| Selected class | Executed lines | Executed branches |
|---|---:|---:|
| Matrix | 145 / 1661 | 73 / 900 |
| AbstractDepictor | 631 / 1551 | 362 / 1086 |
| Canonizer | 1739 / 2388 | 1432 / 2220 |
| Depictor2D | 43 / 67 | 14 / 26 |
| ExtendedMolecule | 1125 / 1911 | 1017 / 2043 |
| IDCodeParser | 11 / 14 | 0 / 0 |
| IDCodeParserWithoutCoordinateInvention | 367 / 1231 | 225 / 820 |
| IsomericSmilesCreator | 371 / 577 | 342 / 598 |
| Molecule | 772 / 1667 | 506 / 1417 |
| MolfileCreator | 175 / 360 | 126 / 291 |
| MolfileParser | 451 / 793 | 248 / 586 |
| MolfileV3Creator | 201 / 315 | 139 / 259 |
| RingCollection | 335 / 435 | 281 / 400 |
| SSSearcher | 602 / 899 | 440 / 822 |
| SVGDepictor | 98 / 123 | 15 / 24 |
| SmilesParser | 438 / 820 | 411 / 814 |
| StereoMolecule | 119 / 238 | 91 / 230 |
| KabschAlignment | 61 / 61 | 17 / 18 |
| Quaternion | 59 / 94 | 4 / 12 |
| Rotation | 35 / 40 | 7 / 8 |
| TransformationSequence | 59 / 74 | 16 / 24 |
| Translation | 21 / 29 | 0 / 0 |
| BondAngleSet | 123 / 265 | 104 / 211 |
| Conformer | 95 / 121 | 33 / 52 |
| SymmetryCorrectedRMSDCalculator | 60 / 60 | 22 / 24 |
| DescriptorEncoder | 267 / 276 | 114 / 128 |
| DescriptorHandlerIntVector | 23 / 25 | 19 / 20 |
| DescriptorHandlerLongCFP | 46 / 53 | 26 / 34 |
| DescriptorHandlerLongFFP512 | 17 / 18 | 14 / 20 |
| DescriptorHandlerSkeletonSpheres | 66 / 75 | 37 / 54 |
| SimilarityCalculatorDoubleArray | 4 / 6 | 2 / 4 |
| ScoringTask | 28 / 29 | 11 / 12 |
| NegativeReceptorImage | 162 / 322 | 70 / 181 |
| ChemPLP | 21 / 372 | 17 / 186 |
| HBTerm | 128 / 133 | 52 / 60 |
| MetalTerm | 94 / 98 | 30 / 34 |
| SimpleMetalTerm | 94 / 95 | 30 / 34 |
| InteractionTerm | 29 / 30 | 6 / 10 |
| PLPTerm | 73 / 73 | 9 / 10 |
| REPTerm | 28 / 28 | 4 / 4 |
| Electrostatic | 42 / 47 | 29 / 36 |
| ForceFieldMMFF94 | 77 / 93 | 30 / 62 |
| MMFFExternalPositionConstraint | 32 / 35 | 5 / 10 |
| MMFFPositionConstraint | 44 / 48 | 15 / 22 |
| Charge | 25 / 26 | 20 / 22 |
| InteractionAtomTypeCalculator | 67 / 175 | 52 / 196 |
| RDFileParser | 70 / 135 | 45 / 84 |
| RXNFileCreator | 30 / 36 | 8 / 12 |
| RXNFileParser | 110 / 117 | 56 / 70 |
| RXNFileV3Creator | 40 / 46 | 12 / 18 |
| SDFileParser | 81 / 179 | 50 / 106 |
| AminoAcids | 45 / 64 | 23 / 36 |
| AtomRecord | 40 / 50 | 0 / 0 |
| PDBFileEntry | 21 / 221 | 3 / 18 |
| PDBFileParser | 118 / 301 | 66 / 148 |
| ProteinSynthesizer | 35 / 35 | 22 / 28 |
| Residue | 59 / 71 | 23 / 24 |
| StructureAssembler | 225 / 318 | 129 / 266 |
| DescriptorHandlerShape | 63 / 153 | 16 / 36 |
| PheSAAlignment | 82 / 176 | 24 / 47 |
| ShapeVolume | 205 / 316 | 51 / 84 |
| CLogPPredictor | 46 / 57 | 16 / 26 |
| DrugScoreCalculator | 11 / 12 | 7 / 8 |
| DruglikenessPredictor | 38 / 57 | 13 / 24 |
| DruglikenessPredictorWithIndex | 31 / 36 | 13 / 18 |
| GlobularityCalculator | 54 / 61 | 25 / 30 |
| MolecularPropertyHelper | 52 / 79 | 53 / 76 |
| ParameterizedStringList | 8 / 8 | 0 / 0 |
| PolarSurfaceAreaPredictor | 77 / 137 | 67 / 146 |
| PropertyCalculator | 19 / 26 | 14 / 14 |
| SolubilityPredictor | 16 / 40 | 6 / 18 |
| TotalSurfaceAreaPredictor | 43 / 86 | 24 / 67 |
| Reaction | 201 / 357 | 142 / 296 |
| ReactionEncoder | 177 / 410 | 117 / 358 |
| ConformerGenerator | 281 / 441 | 180 / 297 |
| RotatableBond | 69 / 206 | 36 / 148 |
| TorsionSetStrategyRandom | 33 / 35 | 23 / 26 |

[JaCoCo 0.8.13](../reports/domain-coverage.json) covers JUnit and StateTrace
on the pin. Standalone runner, full ensemble, historical and cross-toolkit JVMs are excluded.
Regenerate with coverage-java. The initial [graph snapshot](../reports/graph-coverage.json)
remains available for comparison.
