# Targeted Java source mutation checks

Run `python3 scripts/project.py mutation-java` after setup. The
[runner](../scripts/mutations.py) rebuilds the pinned artifact, compiles
mutants in temporary directories and leaves the submodule untouched.
The six [graph mutations](../reports/graph-mutations.json) retain their
state-trace predicates on charge, isotope, mapping, atom and bond CIP,
and ring size. The [domain report](../reports/domain-mutations.json)
pairs each mutated source digest with one named test and a unique
source prefix of its expected assertion. Read the fresh files under
`reports/local/mutations.json` and `reports/local/domain-mutations.json`
only after the command succeeds.

## What counts as detection

For each domain change the source pattern must occur once. A small Java
driver invokes only the listed methods directly. Each starts with a new
test instance and a fresh JVM, using the same working directory for both
runs. Choose witnesses that require no JUnit lifecycle or injected fields.
The first run must pass with the target class loaded from the pinned jar.
Only then is a single changed Java file compiled against that jar and its
output placed first on the second JVM's classpath. The target class must
now come from that temporary output directory.

The second run must fail with a JUnit assertion at the selected call
site. The runner resolves the source prefix to a line at run time and
checks the innermost frame from that test class, including calls through
local helpers. Unrelated assertions, missing debug information, nested
exceptions, timeouts, compilation errors, survivors and wrong class origins
fail the command. No successful report is written for a partially checked
domain set.

## Scientific witnesses

The first seven source changes and witness methods are retained.

| Target | Deliberate error | Required observation |
|---|---|---|
| Conformer | Reverse the torsion sign | The scalar triple product fixes the sine sign. |
| MMFF charge table | Reverse the bond increment | The CSV entry fixes the directed partial charge. |
| BondStretch | Reverse one gradient contribution | The Cartesian derivative must agree with central differences. |
| PLPTerm | Negate the energy | The repulsive ramp must have positive half-height. |
| Gaussian3D | Halve overlap | The coincident Gaussian integral fixes the magnitude. |
| SSSearcherWithIndex | Reverse bit order within words | The per-key search must agree with its designated bit. |
| BondAngleSet | Return zero for connection angles | Neighbour indices and atom indices must agree. |

Twelve additional changes probe the following behaviours.

| Target | Deliberate error | Required observation |
|---|---|---|
| SSSearcher | Collapse rigorous matches to overlapping matches | Each edge in propane gives two orientations of CC. |
| Reaction | Ignore bond order changes | Oxidation of ethanol changes maps 2 and 3. |
| Transformer | Bypass the free valence guard | A tertiary alcohol cannot acquire a further C–O bond order without exceeding carbon valence. |
| RDFileParser | Retain previous fields | The second record lacks the first record's label. |
| MolfileParser | Drop V3000 isotope mass | The formate salt retains carbon-13 in the full atom table. |
| AbstractDepictor | Ignore hydrogen suppression | The isotope and element labels remain when implicit H labels are hidden. |
| ExtendedMolecule | Admit two ortho substituents at the axial threshold | The less hindered control must be ineligible. |
| SymmetryCorrectedRMSDCalculator | Divide by coordinate count | Swapping unlike sites 1.5 Å apart gives 1.5 Å RMSD per atom. |
| DescriptorHandlerIntVector | Use maxima for the intersection | Disjoint unit vectors have zero overlap. |
| DescriptorHandlerSkeletonSpheres | Truncate the full-atom sphere count early | The longest path from each chain position fixes the number of radii. |
| PolarSurfaceAreaPredictor | Count each occupied bin only once | Both carbonyl oxygens contribute to aspirin's polar surface. |
| DrugScoreCalculator | Substitute the low-risk penalty for the high-risk penalty | The four midpoint factors give (3/4)⁴ before the two distinct penalties. |

These are selected changes on one source revision. Several tests check
internal consistency, and detecting these changes does not establish model
accuracy or a library-wide mutation score. Independent scientific review
and mutation coverage of remaining methods are still pending.

## Local verification

On 8b796f0e two consecutive runs detected all six graph and nineteen
domain changes with byte-identical reports. All baseline witnesses passed.
Scratch checks with the drug-score witness rejected an unchanged class
presented as a mutant, a wrong origin, an off-by-one assertion line,
a failing baseline, an injected runtime exception and both ambiguous
and missing source prefixes. Only the designated penalty change was
accepted in that challenge.
