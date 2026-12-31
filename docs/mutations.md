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

Eight further changes target conformer geometry, alignment and flexible
search. They use the passing controls in the [population](population-audit.md),
[rigid alignment](alignment-audit.md), [PheSA](shape-alignment-audit.md) and
[flexible search](flexible-search-audit.md) audits. Each edit is run in
isolation, including edits with the same target class.

| Target | Deliberate error | Required observation |
|---|---|---|
| Conformer | Keep z unchanged when mirroring | The signed tetrahedral volume of 2-butanol must reverse. |
| Coordinates | Exchange the operands of the cross product | The ideal +60° butane torsion must enter its designated gauche basin. |
| Quaternion | Negate the z component of the rotation axis | Rotation about z must agree with the signed sine and cosine formula. |
| PheSAAlignment | Exchange the two Tversky self-overlaps | Direct Gaussian integration fixes the directional denominator for unequal volumes. |
| PheSAAlignment | Give shape the requested pharmacophore weight | The reported total must use the actual contributions with pharmacophore weight 0.25. |
| EvaluableFlexibleOverlap | Skip torsion updates | In the fixed butanol refinement the terminal carbon distance must exceed 3.7 Å. |
| EvaluableFlexibleOverlap | Drop the y translation | Moving only the second evaluator by 0.8 Å along y must change its objective. |
| MCHelper | Multiply the acceptance temperature by 1,000 | With seed 12345 the decrease from 1 to 0.95 must be rejected. |

The geometry checks distinguish handedness and rotation direction even
when distances or norms are preserved. The last three rows exercise
specific trajectories or states. They do not estimate success rates.

These are selected changes on one source revision. Several tests check
internal consistency, and detecting these changes does not establish model
accuracy or a library-wide mutation score. Independent scientific review
and mutation coverage of remaining methods are still pending.

## Local verification

On 8b796f0e two consecutive runs detected all six graph and twenty-seven
domain changes with byte-identical reports. All baseline witnesses passed.
The eight new records also matched a separate run of those edits alone.
The graph report and the first nineteen domain records were unchanged.
Scratch checks with the drug-score witness rejected an unchanged class
presented as a mutant, a wrong origin, an off-by-one assertion line,
a failing baseline, an injected runtime exception and both ambiguous
and missing source prefixes. Only the designated penalty change was
accepted in that challenge.

## Catalyst channels

Inverting the catalyst bit in the combined writer drops the sole Pd
entry when bit 8 is set. The count must be one. Sharing a catalyst
between a reaction and its copy changes the source atom from Ni to Pt
on editing the copy. The source must retain atomic number 28.
Both edits are separate [catalyst witnesses](catalysts.md).

## Spatial signs and force-field scaling

Reverse the signed torsion in Coordinates. A known rotation around +x
then fails the four-point test. Separately omit the MMFF donor–acceptor
depth multiplier. The mixed oxygen–hydrogen pair must fail at the
predicted well depth. See [geometry](coordinates.md) and
[force-field parameters](mmff-panel.md).

## Descriptor headers and isotope units

Replace the ID width in the encoded pair header with the count width.
The independent textual encoder must reject the bytes. Divide the
relative isotope percentage by 100. The direct comparison to the
source decimals must fail. The [lookup controls](lookup-panel.md)
keep both changes separate.

## Electrostatic selection and derivatives

Omit the factor of two when differentiating the inverse squared
buffered distance. Require failure on the accumulated gradient.
Change the strict cutoff to inclusive. Require failure at 5 Å,
separate from the neighboring binary64 inputs. See the
[pair checks](electrostatics.md).

## Challenge after full callable overlap

At 6713125, five deliberate edits escaped a focused review of 17 tests
across five dependency groups with full callable overlap. Rerunning the
four affected suites after strengthening the checks gave 19 passing tests
on the pin and exactly the five failures below with the edits combined.
The regular mutation command isolates each edit. It restricts the missing
mass edit to the mass accessor, while the combined challenge changed
both mass and abundance.

| Deliberate change | Detection |
|---|---|
| Lower the mirror cutoff to 0.001 | A normal just below the old threshold changes sign |
| Force at least three value bits in a ragged array | The two-row fixture changes from `46N` to `4DH0` |
| Replace the pair hash with zero | The pair (2,1) loses its pinned hash of 3 |
| Keep only the two low bits of a tag | The opaque value 4 becomes zero |
| Return zero for missing mass number 999 | Carbon with mass number 999 loses its NaN sentinel |

The hash value, tag preservation and near-degenerate plane threshold
characterize implementation behavior. A different hash can satisfy the
Java equality contract. These controls carry no upstream defect claim.
## Eight controls for conformers, docking and fragment identity

Each mutation below is checked separately. The unmodified pin must pass
the same method first. The required failure is identified by its unique
assertion text in [the runner](../scripts/mutations.py), including when
the assertion is inside a test helper.

| Mutation | Required observation |
|---|---|
| Cap the final ChemPLP strain subtraction at 10 | [Docking](dock-ranking.md) requires −10.2 at 5 Å when the reference energy is lowered by 20. |
| Normalize torsion dissimilarity by a full turn | [Butane](conformer-api.md) requires the shortest rotation divided by 180°. |
| Add the weight when converting a maximum assignment to minimum costs | [Enumeration](assignment-panel.md) must give the same optimum as the selected assignment. |
| Omit the central atom from the centroid divisor | [Tetrazole](ionization-panel.md) places the four nitrogens at x = 1, 2, 3, 4. Their mean must be 2.5. |
| Reverse the second harmonic in the MMFF torsion energy | The [Fourier energy](torsion-parameters.md) must agree at the prescribed dihedral angles. |
| Clear the low bit of the encoded isotope mass | [Stereo round trips](pseudo-stereo.md) must restore carbon-13 on the mapped arm. |
| Store relative catalyst coordinates when absolute coordinates are requested | The [tetrahedral catalyst](catalyst-stereo.md) must retain its x translation within 0.056 Å. |
| Raise the minimum MMP key size from four to five | [Chain fragmentation](mmp-fragments.md) must include both terminal cuts of pentane with four-carbon keys. |

These are deliberate changes to the implementation. The score definition,
coordinate encoding and minimum key size are compatibility requirements.
The controls make no claims about measured affinities or a preferred
threshold for matched molecular pair studies.

## Docking search

Reverse the ranking comparison in DockingEngine and require the returned
scores to remain strictly increasing for the selected butane fixture.
Separately increment the LigandPose seed and check the resulting torsion
step against the expected random sequence modulo 2π. See the
[search panel](docking-engine.md) for the locked and free cases.

## Graph overloads and parallel execution

For the [overload panel](graph-overloads.md), force the copy operation
to include excluded groups, remove the ignored-bond check and suppress
explicit coordinate cache invalidation. Check the resulting atom count,
fragment count and absolute translation response respectively.

By default the domain mutations run one at a time. Use
`OCL_MUTATION_JOBS=4 python3 scripts/project.py mutation-java` to run up
to four concurrently. The supported range is one to eight. Each worker
uses a temporary compilation directory, a fresh baseline JVM and a
separate mutant JVM. Only the compiled witness launcher and dependencies
are shared. The parent collects results in specification order and
writes a report after every witness succeeds. The six graph trace
mutations remain sequential.

The 53 domain results matched byte for byte between the default serial
run using the same compiled classes in a separate directory and the
four-worker project check. Both used the validation module as the JVM
working directory to resolve relative fixtures. Values 0, 9 and a
non-integer worker setting were rejected.

## December 26 extension

Five more edits are in the automated trial. Replace zero peers by one in
the mean distance denominator, visit an unmarked neighbor, return a
nonnegative duplicate index, omit the increment on a strict upper bound,
or substitute false positives for false negatives in recall. The last
two targets lie outside the chemistry package. Their fully qualified
class names are shared by source lookup, loaded-class checks and report
classification. The generated witness dispatch includes the owner so the
same ordered-key sweep can test two different classes.

The 58 domain observations matched byte for byte with one and four
workers. There are six additional graph mutations in the trace runner.
These counts describe selected edits. The suite does not measure a
repository-wide mutation rate.

## December 27 controls

Six additional changes check distinct numerical and chemical contracts.
The witnesses are required to pass on the unmodified JAR and report an
assertion failure at the specified source line with only that edit.

| Edit | Distinguishing check |
|---|---|
| Read the delocalization flag as aromaticity | Five-membered donor rings |
| Ignore the enantiomer reduction | Chain counts below the integer limit |
| Return a length as its uncertainty | Covalent fallback uncertainty |
| Omit the square root in a vector norm | Length of the vector (3, 4) |
| Double the conversion factor from radians to degrees | Quarter-turn text |
| Repeat byte 2 instead of the high byte of an integer | Independently specified mixed record |

The first trial found that the angle conversion was already exposed
through formatting, a nested assertion was reached in the length test,
and the output assertion text occurred twice. The witnesses now identify
the quarter-turn check, the fallback uncertainty assertion directly in
the test class and a unique location in the mixed record. No numerical
expectations or tolerances changed.

## Atom editing and graph-distance controls

Six additional witnesses pin specific failure sites. Reverse the automatic
mapping sign test to lose a manual map. Stop counting bits at one to
underestimate the space for a power of two. Remove the sign from a negative
partial charge. Reduce implicit hydrogen demand by one with a floor of zero.
Keep hyphens during name normalization. Stop path relaxation one pass early.
Each targeted test must pass against the original class and fail at its
designated assertion when only that class is replaced.

## Restraint, reaction, depiction and file controls

Twelve isolated edits supplement the earlier witnesses. Each must reach its
designated assertion. A crash, compilation error or different failure site
fails the check.

| Target | Deliberate change | Independent check |
|---|---|---|
| BondConstraint | Remove the factor of one half | Harmonic energy |
| TorsionConstraint | Remove one displacement factor | Quadratic penalty on either side |
| MCHelper | Return squared radius | Two sites 1.5 Å apart |
| OptimizerLBFGS | Stop at equality | One required step at a positive threshold |
| MMFF Search | Skip the low-end duplicate search | Bounded linear scan |
| DepictorTransformation | Use x offset on y | Affine image of a point |
| ReactionArrow | Repeat the initial x coordinate | Specified descriptor |
| TransformerRule | Shift an endpoint by one fewer bit | Sorted edge code |
| ReactionIndexer | Reverse a C–C order key | Directed single to double conversion |
| MMCIFBlock | Negate the name comparison | Known category name |
| BinaryEncoder | Drop a partially filled final group | Empty array header |
| BinaryDecoder | Flip the low bit of a byte | Known encoding of 42 |
| BitSetTree | Increment every row ID | Limited retrieval of rows 11 and 13 |
| ListWithIntVec | Invert the overlap result | Disjoint pooled fragments |
| MCS | Increase score denominator by one | Path length divided by target bond count |
| SRSearcher | Invert the product test | Isotope mode controls |
| LigandPose | Negate translation along Z | Unit derivative of height |
| ExitVectorPoint | Drop the connection ID | Label copied from input |
| EvaluableFlexibleOverlap | Reverse torsion derivative | Unit bond rotation |
| IntArray | Subtract every entry | Independent list sum |
| RFKnowledgeBase | Double the floor | Zero-density grid |
| MappingScorer | Double the bond-order change penalty | Oxidation costs one |
| ScaffoldHelper | Exclude exocyclic double bonds | Carbonyl oxygen in the scaffold |
| SubStructSearchExhaustiveTreeWalker | Reduce capacity by one | 64 independent carbon matches |
| OutOfPlane | Halve the energy | Analytic angular energy |
| MatrixFunctions | Reverse the centered product sign | Covariance equals one |
| MatrixFunctions | Replace the first tied maximum with the last | Index from signed rational scores |
| DescriptorHandlerBinarySkelSpheres | Shift the bit span forward one position | Last bit before circular wrap |
| DescriptorHandlerBinarySkelSpheres | Change the first exponent to 0.6 | Calibrated score at one-half raw similarity |
| SynthonReactor | Reverse the rotation cross product | Signed quarter turn |
| PPTriangleCreator | Lower the minimum edge length | Triangle just below 2.5 Å excluded |
| PPTriangleMatcher | Swap the conformer IDs | Reference index seven |
| CDXParser | Read a double bond as single | Handwritten XML for a double bond |
| ChemDrawCDX | Export the triple bond bit as double | Raw order field from a two-atom graph |
| PheSAAlignment | Reverse the sine sign | Right-handed Cartesian rotation |

The two CDX mutations reach the same test through different inputs.
XmlReader prints a JAXP notice per document. The reader mutant must
reach exactly the third notice and fail on the second XML order. The
writer mutant must reach four and fail on the triple export before
reading the corresponding two inputs. Both still require the exact
assertion line, class origin and normal exit from the witness.

### Linear models and connected rings

Change subtraction of the learned SVR offset to addition and require
the translated-line assertion to fail. Send an exact zero to the first
class and require the sparse label check to fail. Remove the reversal
after sorting ring lengths and require the first largest-size assertion
to fail on unequal rings. The witness verifies the class origin for the
bundled libsvm implementation as well as the chemistry packages.

### Rigid gradients, order statistics and divergence

Reverse the atom term in the overlap gradient and require the analytic
translation derivative just inside the cutoff to fail. Substitute the
lower quartile for the upper quartile of a float array and require a
failure against the sorted copy. Divide the dense Jensen–Shannon sum
by four and require failure at the independent ln 2 assertion before
any sparse result is checked.

### Empirical torsions, hit targets and atom correspondence

Remove the negative sign in the empirical second harmonic for O/S
centres. Require the V2 comparison to fail. Halve the SVG event radius
without altering the expected default and require the radius assertion
to fail. Add one to written atom maps and check that the original map
can no longer be located in the parsed reaction.

### Common structure, ring charge and fragment size

Use the smaller bond count in the MCSFast denominator and require
the score of a two-bond match against three bonds to fail at 2/3.
Assign the whole negative charge to each type 76 nitrogen and require
the formal charge vector with two −0.5 entries to fail. Exclude the
maximum fragment size and require disagreement with the independent
connected subset enumeration on five vertices.

### Random torsion retry boundary

At seed 24061 the last distinct index set needs attempt 64. Lowering
the retry count to 63 must reduce the number of returned poses to
eight. At seed 22578 a 65th attempt would add a ninth pose. Both
mutations are required to fail at the corresponding count assertions
in [the boundary checks](return-depth.md#early-returns-and-retry-limits).

### Weighted selection

Change the inclusive cumulative comparison to an exclusive one at
the first pentane threshold. Separately divide the uniform contribution
by one more than the number of peaks. Require failure at the exact
endpoint and the rational grid counts respectively.

### Charge transfer, directional coupling and signed surface

Distributing the full negative formal charge to the neighboring
atoms instead of half changes the independently calculated oxyanion
charges. Both directional stretch-bend coefficients would be required
to be nonzero if the inclusion test used AND instead of OR. The angle
set then loses terms where only one coefficient is zero. Clamping
the fitted relative surface area to zero hides a negative contribution
from quaternary nitrogen. Require all three errors to be detected at
the charge vector, complete angle set and signed ratio respectively.

### Model calculations

**Regression and learning.** With two orthogonal predictor columns and
response 2x₁ + 3x₂, the two SIMPLS factors together recover the response
exactly. Replacing the accumulated coefficient matrix with the last
factor breaks the unit correlation check in `LatentScoreTest.orthogonalScores`.
Changing the tanh derivative from 1 − h² to 1 − h breaks
`NeuralLearningTest.numericalGradient`. The expected derivative comes from
a scalar loss evaluated at two centered difference steps. Changing the
numeric tree split from ≤ to < sends 3.5 to the wrong leaf in
`TreeSplitTest.dense`. The two leaf means are 2 and 10.5. The next
representable number above 3.5 belongs in the second leaf.

**Fitted distributions.** Halving every observation weight halves the
component mass while keeping the fitted mean at 3 and variance at 3.
Dropping division by the total mass changes the fitted standard deviation
in `GaussianLawTest.weightedFit`. A mixture of two univariate Gaussians
has four location and scale parameters plus one free mixture weight.
Omitting that weight from the penalty in `MixtureLawTest.ordinaryScore`
changes the penalized log likelihood for two observations by ½ log 2.

## Attributed methods and boundary values

Six additional changes exercise direct assertions. The [method panel](method-panel.md)
describes the independent distance and similarity calculations.

| Target | Deliberate error | Required observation |
|---|---|---|
| AtomicFloat | Treat expected negative zero as positive zero | Compare-and-set distinguishes their encodings |
| AtomicFloat | Convert to int before widening to long | Large values retain the wider range |
| MMFF PeriodicTable | Exclude zinc at the endpoint | Atomic number 30 remains in the transition block |
| Regression forest | Return NaN without out-of-bag samples | Full sampling on a constant feature gives zero error |
| Squared distance | Drop the final coordinate | A differing high bit contributes its square |
| PPGaussian | Use the receiving donor's direction twice | The angular contribution changes with the partner |

## Four positive method paths

The [individual windows](method-panel.md) also motivated four changes
that leave an object available to the caller but alter its semantics.

| Target | Deliberate error | Required observation |
|---|---|---|
| ListWithIntVec | Compare only set cardinality | Different selections of equal size differ |
| IntVec | Compare only word count | Each distinct sequence is unequal to every other one |
| ChargePoint | Share center coordinates with the copy | The two coordinate objects must be distinct |
| Regression forest | Exchange tree count and node limit | Three trees are present even with a two-node limit |

## Chemistry routes

The [five new tests](unmapped-audit.md#executable-checks-for-the-five-routes)
include four deliberate changes. The target assertion has to detect
each one.

| Change | Required observation |
|---|---|
| Penalize an aromatic neighbour in guanidine | The preferred C–N bond is doubled |
| Ignore all reaction centre vetoes | No nonzero map may join a forbidden pair |
| Treat a single SMARTS value as an unresolved interval | The parser returns an empty warning |
| Reverse the ring closure direction in the SMILES writer | The two directed ring edges have equal slash signs |

The first closure check relied on parsing the output again and the
mutant survived. In a separate comparison using ring digit 1 and an
initial forward slash, RDKit canonical SMILES agreed on all 36 original
pairs and on none of the changed pairs. The assertion now checks
the written directions directly, independently of either parser.

## Back substitution

Change division by a nonzero singular value to multiplication in
NumericalRecipes.svbksb. The [independent column controls](svd-panel.md)
must reject the returned solution while the decomposition itself still
passes reconstruction and orthogonality checks.

## Quinone assignment

Prevent every quinone conversion by making the minimum score unreachable.
The [ring test](quinone-orders.md) must detect the lost carbonyl at the
terminal bond assertion. It tests both matching and incompatible positions.

## Fragment transport and stereo priorities

The Base64 close witness writes across suspension and resumption.
Dropping the final flush loses the last group. The [MMP panel](mmp-images.md)
checks the caller separately.

In [SpiroPriorityTest](spiro-priority.md), placing the R comparison
rank below S reverses a junction flag. In the [RXN panel](reaction-priority-shift.md),
omitting duplicate atoms for multiple bonds changes the tetrahedral
label. Reversing comparison of unequal child counts changes the alkene
label. Each mutation must fail its designated descriptor assertion.
The evidence collector requires 151 domain mutations and six graph
mutations. The first expanded run detected all four new mutations
and was rejected by the previous 147-domain count.

## Shared mutation witnesses

Two mutations target ClassifierCarbonTest.electrocycles. One changes
the reported ring size, and one reverses the closure decision. A
third changes the Cope strand length. The [classification examples](classifier-output.md)
give their independent expectations. Two additional mutants disable
detection of a second anchor and propagation through an intermediate
group. These are checked against [enumerated alternatives](meso-anchor.md).

When two mutants use the same class and test method, the Java switch
needs only one dispatch case. Mutation jobs and expected assertion
locations are still checked separately. With this extension the
required count at that stage was 156 domain changes plus six graph changes.

## Fragment arrivals

[FragmentArrivalTest](../validation/java/src/test/java/FragmentArrivalTest.java)
reuses the worker for one, zero and three fragments. The input pipeline
inserts the next entry just after an empty poll and before the worker
checks completion. This fixes the event order without sleep-based
synchronization in the test. Exiting the loop at that point loses a
queued fragment and fails the output count. This covers the worker
retry branch, leaving the outer coordinator's timing independent.

The worker adds one domain change, bringing the total to 157 plus
six graph changes.

## December 31 polar, drawing and queue controls

The [polar image check](polar-image.md) catches a fixed acceptor type
after clustering. The [drawing check](cell-depiction.md) detects a
missing disabled colour override. [SimilarityDrainTest](../validation/java/src/test/java/SimilarityDrainTest.java)
coordinates two workers with a barrier immediately before the last
poll. Both have seen the item at that point. Exactly one must get an
empty result. The public calculation must deliver one score and one
matrix entry, equal to the binary32 result for the cosine of (1,0)
and (3,4). Repeat on the same engine three times. Reflection replaces
only the queue so the event order can be forced. Zeroing the matrix
entry still delivers a result and fails the matrix assertion.

## December 31 · rotor locks and inversion gradients

- Index the rotation directly by its position in the list of permitted
  moves. [ConstrainedPoseTest.mixedOrder](constrained-pose.md) compares
  the measured displacement with the rotation on the original bond.
- Drop the projection onto the second direction in one derivative.
  [MmffPlaneAtlasTest.obliqueGradients](mmff-plane-atlas.md) compares
  the accumulated derivative with a finite difference at an oblique site.

## December 31 · loss of terminal isotope asymmetry

Keep the old helpers on a non-hydrogen mass edit. After carbon-13
removal the two ends of the shortest [alditol](alditols.md) are
identical. The mutant retains a count of one where zero centres are
possible. AlditolTest.terminalCarbon checks the count after requesting
CIP helpers.

## Gram operator

Add one to the first returned entry of the dense Gram product.
[GramOperatorTest.products](../validation/java/src/test/java/GramOperatorTest.java)
starts with the one-by-one matrix [−6]. The unit vector must give 36.
The mutation produces 37 at the zero-delta assertion. The witness
loads the package-private class by name, checks the code source of
both copies and accepts only the expected matrix factory message
followed by the assertion receipt. The first full attempt rejected
the extra factory message even though the assertion fired.

## Ring opening order

When completing a ring, substitute the position of its closing digit
for the stored location of the opening digit. RingMethineTest must fail
at the CIP label in check. The first F–C–O traversal changes from R to
S. The direct structural checks still succeed.

## Radial kernel width

In SVMRegression.setGamma double the supplied gamma. Require the
prediction check against exact powers of two in [CubeSvrTest](cube-svr.md)
to fail. Both fitted and off-grid predictions enter the maximum error.

## Relative parity pairs

In Canonizer the single-feature deletion was extended to groups
of two. RootedRingTest.axisParities then found a missing assigned
parity at line 106 in the synthetic even cycle. The negative control
uses the pin independently of the uniform-ring correction.

## Methane and water sites

Set the MMFF van der Waals radius correction coefficient to zero
for the branch without a donor. Both fragment orders in VdwMixingTest
then failed at the radius assertion. The registered control requires
methaneFirst to fail there.

## Reflected peak weights

NaturalInverseTest checks six traversal pairs across three direct COD
rows and their generated inverses. In a disposable TorsionDB copy,
retain the forward frequency list when reflecting peaks. The iodine
example then assigns 42 instead of 58 to 67°. The missingOrientations
test fails at examine line 46. Stored orientations still pass.

## Clamped water

In the MMFF94 override of zeroGradient, clear y twice and leave x
untouched. ClampedWaterTest.shiftedAngle detects a frozen oxygen
moving 0.048 Å in exercise. The superclass change alone has no
effect when the override is dispatched.

## Mapping-only reaction codes

Omit maps only when the mode is exactly INCLUDE_MAPPING in
ReactionEncoder. BridgeheadTest.bothEnds passes the full-code
checks and detects the missing atom map at verify line 44.

## Zinc coordination radius

Moving the ChemPLP metal site radius from 2.2 to 3.2 Å puts the
vacancy out of range of the native probe. ZincShellTest.vacancy
detects the missing contribution at the probe assertion.
