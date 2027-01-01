# Decision history (append only)

## 2026-12-19 · Bootstrap
Adopt brief revision 1 without changing scientific defaults. Preserve the supplied
original. Use Linux, Python 3.12, JDK 21, gitlink and exact upstream lock. Use
isolated git archive and a reduced build POM to avoid loading upstream publishing
extensions. Match Java 8 source/target, JavaFX 11.0.2 and unfiltered resources.
Fix the archiver timestamp. Use a SHA-512 checked Maven 3.9.9 distribution and
project-local repository. Resolve OCL only through an absolute system dependency
to that archive build, check its code source and resource bytes. The bootstrap
artifact is a local validation build with its own metadata. Do not redistribute.

Use javac Trees and language model for attribution, ASM for erased public JVM
signatures and file-level SCCs for scheduling. Keep nested types in their source
unit. Hash home-directory constants, retain classpath resource names. Use JSON
for contracts and mappings. Use exact comparison v1 and a provisional baseline
with no automatic promotion. Count distinct successful Java IDCodes as a
reproducible identity measure, with traversal and H normalization caveats.
Gate implementation deliberately has no success path during Bootstrap.

Original contribution license, name clearance, scientific exception approval and
future gate certification remain with the owner and independent reviewers.

## 2026-12-19 · Molecular state and identity

Keep the existing CLI and provisional pilot unchanged. Use a separate offline,
schema-validated Java executor for stateful traces. Store outputs in their own
provisional JSONL and separate commit. Apply exact field checks, independently
derived graph invariants, labelled permutation orbits and explicit negative
controls. Keep source mutation builds isolated in temporary classpaths. Verify
the untouched witnesses first. Keep the locked upstream jar unchanged.

Count explicit public calls from attributable test and runner call sites in
place of the initial hand-maintained subset. Distinguish these from measured
branches and lines and from behaviour sign-off. Keep original curated Python
names. Add checksum-pinned JaCoCo 0.8.13 tooling for coverage only. See
[dashboard](dashboard.md) for denominators and scope. Keep two open upstream
findings. Do not patch upstream, accept a divergence or silently refresh caches.

### Scoped automated challenges on 2026-12-19

All used pin 8b796f0e9e24d0e216baf42419806ed62f863ccf and the local jar
e11b6207c78d1548bc5b8e71e95fbf02a7e744caaa0101fcb793a0a7955cdced.
These checks carry no human approval or baseline promotion.

- Stereo agent challenged GraphStateTest (043aaad) and independently reproduced
  both cache failures without parsing. [Probe](../validation/regression/HistoryProbe.java)
  SHA-256 ddc3579e327acbf3c0b781956496c8ab1df6f4238d73a78804f7bd8a39593894.
- Graph agent challenged HydrogenHelperTest (bb0b784) and RingStateTest
  (60d2452ded08e96bd7a5e824f413ca09c31a25ed9cbc5ab2e8fc6a5bc4a0abbc).
  Scratch checks covered 1,152 ordered and directed H placements, 297 ring
  cuts and three reductions. Limit Surefire fork duration for stalled workers.
- Hydrogen agent reran StereoIdentityTest (0e54d84) and challenged the
  [shared cases](../validation/datasets/SHA256SUMS). Five altered observations
  escaped aggregate scientific predicates. Added indexed CIP, isotope retention
  and independent shortest-cycle checks. All five now fail those predicates.
  The agent independently counted five disjoint hexane orbits of sizes 360,
  360, 360, 120 and 90 for CanonicalOrbitTest
  (f37ddb688e6a56e93e924bb50c9ddda45e05918921c9d7cee042db88f6ef6542).

## 2026-12-19 · Upstream review

Submit graph-001 (PR 188, b6f5c061) and graph-002 (PR 189, a34a36ab)
separately against OpenChemLib 9cb9923f. Track links in the
[discrepancy register](../validation/deviations/open.json). Keep pinned
observations and the Rust gate unchanged pending review and revalidation.

## 2026-12-19 · Cross-domain Java evidence

Keep source-level cases separate from shared observations. Include
org.openmolecules in attributed calls and JaCoCo instrumentation. Test
historical revisions in isolated directories with explicit code-source
checks. Use generated paths for exact reversal and valence oracles.
Treat numerical thresholds and [all seven findings](../validation/deviations/open.json)
as pending scientific review. Preserve the original pin and both baselines.

Independent automated challenge by the shape agent on 2026-12-19 used
SearchReactionTest.java (SHA-256 aa4ec5ce4f345e250064604ec5dd4f33342523d01e8abd8446bd26f8c084f100),
search/cases.json (dd9c54ede43d3e0108e6267d3017dae2375f7f89a8bff03b12b05fc64f1fc5a6)
and [Refute.java](../validation/regression/Refute.java)
(d3aab57bd243d6e715e908ec49760f06e3ca598140cf04e9cafd4118c16cef83).
All 16 switches between matching modes retained stale features and all
16 bijections were rejected across four helper requests. No disposition
or exception approval was granted.

## 2026-12-19 · Review scope and corpora

Keep the NCI example distribution local and retain only aggregate results and
exception IDs. Use RDKit as an independent implementation for selected
graph invariants. Repeat the complete CNO development panel and NCI check
on master, manual and scheduled CI. Bind project scripts, inventory, contracts,
validation files, benchmarks, reference lock and resource hashes in the
[pending review index](../validation/review-inputs.json). The index supports
change detection. An independently checked positive evaluator and reviewer
record remain prerequisites. No scientific threshold or exception was approved.

## 2026-12-19 · Independent challenges

The search agent independently rendered the SVG case at 086f2de
(DepictionTest.java SHA-256 023b20c3de582eef4a4d0aca3348b5c18cde976359f812e30de24cf6f11131d3).
The formats agent reproduced both shape cases in an isolated build at
effe319 (ShapeTest.java SHA-256 da854c622b87ee52cc3e7506f1503cd1aee17888faa845ce14383d238a751f0b).
See the [review queue](upstream-review.md) for findings and limitations.
These automated challenges confer no scientific acceptance. Extend the
reaction negative controls after the map-zero counterexample and include
smile and info packages in runtime instrumentation.

## 2026-12-19 · Five additional upstream PRs

Submit separate fixes against Actelion/openchemlib master 9cb9923f.
The [review queue](upstream-review.md) links search-001 to PR 190,
reaction-001 to PR 191, shape-001 to PR 192, shape-002 to PR 193 and
depiction-001 to PR 194. The SVGs in PR 194 are linked to commit
07bb46d672f9c781d555c647cead05da80822d72 on the fork. Keep them outside
the Java diff. All seven discrepancies remain pending independent review.
Only the PR links changed in the hashed validation inputs.

## 2026-12-19 · Seeded sampling, reaction files and indexed charges

Measure [raw conformer choices](ensembles.md) separately from returned
geometries because collision handling changes the population. Keep the
full repeated experiment in CI and a first-seed check in JUnit. Compare
MMFF94 [indexed charges](parameters.md) as well as their sum, since
redistribution can preserve the net charge. Record the three bond-code-4
rows for provenance review. The lookup sweep covers codes 0 and 1.
Exercise [RXN connection tables](reaction-files.md) with the embedded
shortcut disabled and compare complete participants after parsing.
Track declared participant loss and [axial OR loss](axial.md) as open
characterizations. No upstream change or exception is accepted here.

## 2026-12-19 · MMFF94 differential comparison

Run the [charge comparison](parameters.md) in the existing isolated
RDKit job. Reuse the Java test preparation path for explicit hydrogen
placement. Check parent indices before comparing atomic charges. Keep
tool agreement separate from hand calculations and parameter provenance.

## 2026-12-20 · Axial stereochemistry and RXN tracking

Record upstream PRs [195](https://github.com/Actelion/openchemlib/pull/195)
and [196](https://github.com/Actelion/openchemlib/pull/196) in the daily
local watcher and discrepancy registry. The isolated patches passed 24
axial checks and 32 RXN checks respectively. With corresponding expectations
changed only in a scratch suite, both isolated builds and the combined
nine-patch build passed 99 portable tests. The pinned observations remain
unchanged while review is pending.

## 2026-12-20 · Eleven additional discrepancies

Count distinct causes once. For example, the missing spring factor in
two MMFF classes is one issue, as is the hydrogen query loss in two
MOL writers. The gradient offset can be reproduced with unit spring
constant and the scaling error can be reproduced on atom zero. They
have separate controls. The two selected-mean methods share a divisor
and count once.

Recompiled all four audit classes against each unmodified JAR. All 22
methods ran with no skips on the pinned source and upstream 9cb9923f.
Eleven record current behavior and eleven check the expected relationship
on control inputs. Keep all findings pending independent disposition.
The ordering problem in reaction-003 is already noted in upstream source.
New means newly recorded here. No claim of first discovery is made.

## 2026-12-20 · Upstream submissions and merge tracking

[PRs 197–207](upstream-review.md) were submitted as eleven separate changes
against master. Their titles, bodies, head commits and changed file contents
were verified against the reviewed copies. PRs 188–196 were merged upstream.
The daily watcher covers all 20 PRs. A merge does not change the pinned
Java version or approve an exception.

## 2026-12-20 · Review of new Java discrepancies

Reproduce each candidate on both the pin and current upstream. Challenge
the contract, preconditions, caller expectations and alternative explanations.
Retain a control and a failing regression with corrected expectations in a
separate overlay. Check the isolated patch, then rerun the combined build.
Keep characterization tests and accepted references unchanged by patch trials.
The two metal gradient errors require a joint fix because the angle change
alone worsens the two-neighbour case. See [fixed poses](interaction-audit.md).

For confirmed defects prepare local review drafts with passive descriptions
and reproducible examples. Only explicit user approval of the exact revision
and text authorizes submission by the local review service. Space submissions
by at least 60 seconds. Track returned numbers in the local merge watcher.
Record upstream decisions separately from validation sign-off.

## 2026-12-20 · Evidence identity and validation order

Bind the JUnit record to the exact class and method pair and the JAR
actually inspected. Check the full method map and reject a missing,
duplicated or substituted result. Keep parser success, toolkit sanitization
and Java validation separate. The [seeded NCI checks](chains.md) retain
order and the first validation failure even if more than one rule applies.

## 2026-12-20 · Joint PDB assembly review and timing controls

A correction to the cysteine key alone exposed loss of sulfur. Resolving
the OXT record alone still duplicated oxygen when OXT was missing. The
coupling path depended on the duplicate. Review pdb-001, pdb-003 and
pdb-005 together with the [template and chain controls](pdb-audit.md).

The warmed [domain protocol](domain-benchmarks.md) now waits for JIT
compilation and reports drift as well as fork spread. Correct results
are mandatory in each sample. No timing threshold is a chemical criterion.

## 2026-12-20 · Rehearsal of release checks

Separate the [packet consistency exercise](release-checks.md) from real
authorization. Negative tests regenerate digests after malformed changes.
An independent challenge found that string membership could masquerade as
a list of executed methods and a missing identifier could compare equal to
another missing identifier. Enforce exact container types, complete role
sets, canonical labels, valid digest shapes and distinct review identity.
The production scope, scientific judgments and trusted reviewer binding
remain unapproved.

## 2026-12-20 · Approval and regression boundaries

Bind an upstream approval to one diff, parent, commit, title and body.
Keep publication local to the review service. Check upstream and the
existing branch before creating a PR, record its number, and serialize
submissions with a persisted 65-second pause. No approval is inferred from
a successful test, a file export or a previous submission.

Keep the paired [isotope cases](cip-audit.md) together because both
hydrogen counting and deferred mass comparison are needed for the mixed
fixture. Keep the four [alignment changes](shape-alignment-audit.md)
separate. Score direction can be checked independently of the pivot.
Only use the corrected pivot for the absolute score comparison.

## 2026-12-20 · Independent identity and population checks

Check [alkane identities](alkanes.md) by independent tree codes as well
as enumeration counts. Keep coordinate-free decoding separate from
cached IDCodes. Run the C14 subset on changes and C18 on schedule.
For [conformer streams](population-audit.md), reserve separate seeds and
repeat entire JVM invocations. The returned frames share search history.
Do not treat frames within a stream as independent draws.

## 2026-12-20 · Constructor aliases and indirect resources

Retain all source IDs. Replacing implicit constructor keys caused the
inventory guard to reject vanished declarations. Keep the exact compiled
signature as an alias with the ordered captures. Match the public API
directly and account for compiler additions separately. The
[inventory audit](inventory-audit.md) records the independent checks.

Resolve dynamic call targets with javac. Classify loaders separately
from verified reads. Optional atom type inputs remain classpath resources.
Test the actual tables, then use valid positive counts at the 32-bit sum
boundary to exercise the accumulator without modifying packaged resources.

## 2026-12-20 · Review scope and evidence freshness

Use [owner groups](scope.md) to prioritize individual API reviews without
assigning coverage to untested overloads. Include all five namespaces from
the pinned JAR in JaCoCo and reject any new namespace until it is classified.
The [batch checks](batch-audit.md) compare IDs, errors, chemical output
and fingerprints under bounded cooperative scheduling.

A [run record](run-evidence.md) now joins verification, coverage and mutation
outputs. The first trial correctly rejected collection after a broken
documentation link stopped verification. Restoring the scope summary
allowed the rerun to finish. A separate review demonstrated that a source
package named target and linked source directories could escape the
earlier digest scan. Exclude only the pilot output tree and Python cache
artifacts. Reject symlinks. Recheck phase rules during collection.
Serialize commands that share the Maven target, re-read completion records
and reconstruct coverage and mutations before accepting a local aggregate.
Review and authorization remain separate.

## 2026-12-20 · Wide matrices and isotope conventions

Check both rectangular LU factors against row-pivoted reconstruction.
Underdetermined solves remain outside the square solver's contract.
Check formula equality against elemental composition including D and T,
independently of measured mass. Keep the proposed deuterium correction
separate from formula equality. The existing oxygen-18 table differs
slightly from the modern reference. Record the source-table difference
and preserve the reference revision. See [formula evidence](formula-audit.md).

## 2026-12-20 · Release-scale identity diagnostic

Increase the synthetic carbon tree panel through C21. Keep the nightly
C18 protocol and run the longer C21 protocol explicitly. Cross-check
enumeration with labelled totals derived from Prüfer words, including
the symmetry of equivalent halves. This is a size and identity study.
Its narrow synthetic chemistry does not satisfy the diverse, independently
held-out release corpus requirement.

## 2026-12-20 · Reaction catalyst representation

Treat participant count and catalyst count separately. Extractor null,
an empty catalyst list in a decoded reaction and an omitted writer field
represent different API contracts. Use a fresh Canonizer to compare the
coordinate-free case as documented by StereoMolecule. Retain direct
atomic-number, charge and isotope checks independent of canonicalization.
See [reaction catalyst evidence](catalysts.md).

## 2026-12-20 · Component review of geometry, cycles and parameter lookup

Report callable reach separately from completion. For Coordinates, track
all declared methods and constructors, the three mutable fields and the
class declaration. Check time-independent bounds for unseeded random
points only. Keep scale-dependent degeneracy rules, comparison semantics
and nonfinite inputs visible as review limits. For the ring panel derive
cycles from paths and the cycle space before consulting the helpers.
For MMFF read source table keys independently of OCL and differentiate
the buffered water-pair terms at the specified separation. These checks
establish implementation properties within the tested regimes.

## 2026-12-20 · Dependency groups and scaling controls

Keep the component evidence under the same recomputed scope digest.
A group with no public callable signatures receives no blanket credit.
Count both an explicit call and observed execution for each signature,
without treating the aggregate intersection as case-level attribution.
List missing dependency overlap transitively. Separate nonnegative
count similarity from bit-set similarity and check rotation scale
invariance against quaternion multiplication. See the [comparison
build](upstream-review.md#transformation-and-bit-vector-replays).

## 2026-12-20 · Table publication, lookups and raster evidence

Use separate encoders and an unmodified two-thread watchpoint replay
to check first-use visibility. Use an isolated class copy only for the
deterministic regression. Check packed bytes independently before
round trips. Distinguish peak-relative abundance from isotope fractions.
Compare Java2D primitives within a host and pin the physical font by
digest for the separate repeat. No font is bundled.

The hosted check for 9216857 rejected a stale review index. Two locally
verified comparator files were missing from that commit. Follow-up
e5f6cf2 supplied both, with all 142 indexed input digests intact.
Check the committed objects against the review index before pushing.

## 2026-12-20 · Raw pair derivatives and convergence

Use the derivative of the pair energy for raw MMFF electrostatics.
Check the reported gradient multiplier separately from the vector
used by the optimizer. Keep the existing threshold and the two
multiplications unchanged in the proposed upstream patch. Record
the loose stopping example even though the default minimization
comparisons produced identical results.

Freeze the [paired conformer design](powered.md) before collecting
the two replays. Treat a common seed as one block across conditions.
Compare mean differences across independent blocks, retaining all
returns and refusing a change in the input or executable during a run.
The screen is development evidence only.

Use [cycle symmetry](ring-corpus.md) to predict constitutional equivalence
independently of both cheminformatics libraries. Include every traversal
through size six in CI. Run sizes seven and eight and the RDKit comparison
on schedule to limit the cost of individual pushes.

Follow full callable overlap with deliberate changes to the implementation.
The [first five challenges](mutations.md) exposed missing assertions even in
groups where all public callables were entered and explicitly targeted.
Keep exact implementation observations separate from scientific expectations.

Use even-length runs of CHX sites in the [stereo corpus](stereo-chains.md).
Unequal carbon path lengths make each site stereogenic regardless of the
other markers. Separate reversal equivalence from mirror equivalence.
This allows exact meso counts without relying on assigned CIP labels.

Accept the [paired screen](powered.md) as development evidence on its
prespecified endpoints only. The shared-seed analysis and separate
angle calculation are exploratory. Count 8,192 blocks once, even after
exact replay. Further work must address later returns and energies.

Track [canonical-001](canonical-audit.md) at the level where information
loss was reproduced. A field packing error is sufficient for a focused
fix. Claims about whole-molecule identity require separate witnesses.
Preserve the pin's result alongside the corrected expectation.

The follow-up [query experiment](canonical-audit.md) demonstrated a split
between orderings of the same molecular query. Track that result
separately from the simpler comparison of two packed rank keys.

Exercise both outcomes of the [notification timer](force-field-events.md)
with a synthetic field. Use the protected interval in the fixture so the
production clock and default MMFF behavior stay intact. Retain raw coverage
counts across runs, including earlier timer-dependent variation.

## 2026-12-21 · Upstream merges and Maven availability

Retain the pin and isolate expected changes in a [comparison build](upstream-review.md#upstream-replay-on-2026-12-21).
A single method may exercise multiple PRs with different merge states.
Review the individual assertions in those methods.

The [f5ed5e7 workflow](https://github.com/ManuelSe/ocl-rs/actions/runs/50685769859)
received four HTTP 429 responses for the Maven archive. Its rerun
passed. Use the Apache archive on the final attempt for this binary.
A local simulation of three 429s followed by the actual fallback
installed Maven 3.9.9. Both downloads had identical bytes and the
same pinned SHA-512. All four offline download tests passed.

## 2026-12-21 · Assignment, charge features and reaction fields

Use a bounded sequence of public Hungarian algorithm steps to show
nonprogress. A separate JVM timeout corroborates the loop. Keep signed
costs separate from the nonnegative inputs used in the two chemical
examples. Start the proposed minimum search at positive infinity to
preserve the prior fallback for empty covers and skip NaN comparisons.

Check potential ionization sites against the detector rules. No pKa
estimate is inferred. Separate framing of 3D reaction fields from
preservation of catalyst stereochemistry. Test both with synthetic
records so chemical feasibility is outside the comparison.

## 2026-12-21 · Separate runs for proposed corrections

Keep all original characterizations in place and compile
[alternative test expectations](correction-checks.md) in isolation.
A second agent identified five additional affected methods outside
the focused registry pairs during development. It also demonstrated
that an extra null outcome could escape a comparison using dictionary
defaults. Run the entire inventory, match the exact key set, require
actual per-method completion and reject the extra null in a negative
control. A broader run also caught the two assertions in the shared
scale panel, which require both the quaternion and Tanimoto fixes.

Separate the public IdoScore update failure from the normal scoring
path. Use finite differences to test the raw restraint and rotational
gradients. Report final minimizer displacement after alignment as well
as the energy change. Keep the ordinary-angle MMFF branch unchanged.
The mirror tests distinguish incompatible pairs from repeated use of
the same chiral arm. Changes in encoded stereochemistry require
explicit review even when corrected codes survive round trips.

Use one patch for chirality-002 and chirality-003. A balance check alone
still permits multiple assignments to the same mirror partner in the
two-pair case. Require the balanced round trip separately and restrict
the proposed choice of partners to interchangeable terminal arms. In
the synthetic panel 91 of 168 IDCodes changed. This makes compatibility
with stored codes a material review question.

## 2026-12-21 · CCD partition and angle tables

Partition the [CCD](ccd.md) by heavy element counts before sending
development records to Java. This prevents formula-equivalent entries
from crossing the split without asking either canonicalizer to define
a family. Keep failures and an empty structure. Missing mmCIF values
are distinct from zero. Do not compare invented coordinates as fixed
input data. Use only the SDF and mmCIF source values to decide which
positions are absent. Compare the graph on all successful reads.

The WUX exception also occurs with a synthetic phosphorus example within
the valence limits. Keep the tied ligands paired. A broader guard based on
the total number of neighbors suppressed previously assigned E/Z values.
Treat mixed torsion flags, cache state and angular periods separately.
Use a concurrent cache for inverse entries populated by parallel lookups.
Do not infer safe concurrent reinitialization from that test.

## 2026-12-21 · Reproducible upstream reports

Include a small Java reproducer in the PR body whenever practical. Verify
the exact example on the parent and the isolated patch. Use a short procedure
when a fixture, multiple processes or timing constraints would make a snippet
misleading. Keep previously approved text intact. The review preview and the
submitted Markdown must carry the same example.

Keep the bridge enumeration separate from the fast suite. Run through seven
atoms on changes and ten on scheduled builds. Count a dispatch candidate as
an explanation to investigate, without awarding coverage to an abstract
declaration or treating a covered body as proof of a particular call path.

## 2026-12-21 · Docking replay and MMFF vectors

Use a translated receptor and a hand-placed ligand to detect mistakes in
the coordinate frame. Limit replay claims to the tested starts. Keep the
independent pair sum separate from strain terms evaluated using OCL.

Treat a rounded cosine outside the trigonometric domain as a numerical
problem. Test the equality contract separately. Changing approximate
equality affects public callers even when the checked calculations agree.
Keep both proposed changes separate from the pinned reference.

## 2026-12-21 · Independent input checks and MMFF defaults

Verify completeness of path profiles and their labelings separately from
the generator. Require an independently shuffled construction in addition
to reversed insertion. Class counts alone cannot detect every lost input.

Test fallback parameters in both directions and compare isolated energy
terms with independently calculated values. Keep these checks separate
from claims about the scientific accuracy of the parameterization.

## 2026-12-21 · Overloads and mutation scheduling

Exercise overloads with matched inputs and independent index predictions.
Keep explicit cache invalidation in coordinate tests. Restrict the claim
to translation response under the selected 2D encoding.

Allow opt-in parallelism for independent source mutations. Keep the
default at one worker, maintain JVM isolation and preserve report order.
Compare the serial and parallel reports before relying on parallel runs.

## 2026-12-21 · Input order

Check each generated ring and stereo record by independently reconstructing
its position in the input space. Require complete replay digests in
addition to class counts. Keep performance measurements provisional
when concurrent workloads or fork variation affect timings.

## 2026-12-21 · Coordinate decoding

Use an independent horizontal-bond constraint and compare complete
conformer coordinates with the full decoder. Treat origin, displacement,
scaling and reversed tree edges as one correction to the same method.
Check the byte-array record separator independently since its failure
persists with corrected coordinates.

## 2026-12-26 · Release comparisons and boundary evidence

Keep measurements on a tagged release separate from the pinned observations.
A merged fix does not approve a changed scientific result. Track additional
failure sites for the same defect in the correction check without counting
them as new findings. Record helium's MMFF row key as a compatibility
observation until its intended value has independent support.

## 2026-12-26 · Mutable outputs and storage

Test a reused fragment mask against a fresh output for the same root.
Preserve spare slots and check the existing exception when a root has
no slot. Document the compatibility risk for callers using existing
marks as barriers. For mutable numeric arrays, test logical size
separately from capacity. Stop a self-append reproducer at its first
attempt to read newly appended data so that failure stays bounded.

## 2026-12-26 · Candidate checks and V2000 semantics

Require explicit IDs and exact recorded failure sites for any remaining
candidate regressions. Treat an unexpected improvement as a reason to
inspect the evidence. Keep approved observations and the pin unchanged.
For V2000 examine the actual connection tables even when an embedded OCL
code would recover a richer reaction. When retaining one relative stereo
group, preserve the original first group on a tie for largest.

## 2026-12-26 · Query and exchange comparisons

Require matching ring environments independently of the reader's query
bit encoding. Compare atom lists as sets and check their sorted storage
contract separately. Exercise fragment-to-fragment matching as well as
ordinary targets. For mixed stereochemistry, compare independent identity
classes across direct export and IDCode decode, retaining each traversal
as a separate input. A grouped release operation must use a test eligible
for the claimed behavior on both the alias and its representative.

## 2026-12-26 · Dependent returns and numerical boundaries

For conformer transitions use one paired observation per seed block per
contrast. Treat the second JVM capture as a replay. Keep exhaustion in
the outcome space and report whole-sequence counts alongside the paired
test. Record the independent sampling diagnostic separately from the
prespecified interval checks.

Check positive MOL substitution counts after reading all bonds, isotope
and charge records. Preserve the legacy negative sentinels and record the
approximation for counts above the drawn degree. Check both the cosine
and its downstream angular scores for collinear vectors. Keep zero-length
and nonfinite inputs separate from valid near-boundary cases.

## 2026-12-26 · Radius provenance

Keep radius values and selection behavior unchanged. The observed
covalent column agrees with the maximum available over bond orders for
every element. Treat the single-bond description as a documentation
issue, with no new numerical exception. Record the differences between
independent van der Waals compilations separately.

## 2026-12-26 · Flexophore storage

Count pairs by the number of edges removed from a complete graph.
Check labelled bins independently of histogram generation. Preserve
the distinction between an initialized empty array and missing storage.
The null destination on initial copy is tracked separately from
same-size array reuse. Neither the shared tables nor the source
histogram should be changed by the comparison.

## 2026-12-26 · Cluster and distance conventions

Group by membership including the centre. Preserve the existing
minimum score and tie order. A distinct final group needs no subsequent
comparison. Retain the distance convention of lower bin edges divided
by the range. The endpoint description is a documentation issue only.

## 2026-12-26 · Paired flexophore repair

Keep flexophore-002 and flexophore-004 independently registered. Review
them together because an isolated loop adjustment exposes 1,496 new
storage exceptions in the downstream sweep. A pre-write capacity check
preserves the existing buffer policy for unfinished nodes and leaves
duplicate increments unchanged. Compare the finalized source as well
as the returned summary because summarization mutates its input.

## 2026-12-26 · Timing variability

Keep the default and fixed-affinity measurements separate. Record
variation in each workload and worker count, including slower runs.
The same correctness checks and thresholds apply to both CPU sets.
Retain the raw evidence locally and withhold release performance claims.

## 2026-12-27 · Isolate bridge replay output

Keep Java measurements in a new file per replay. JVM messages remain in
the CI log. A byte mismatch still fails without filtering or automatic
acceptance on retry. Save bounded evidence from the first unequal row
on failure. The unarchived profile 123 discrepancy stays unresolved.

## 2026-12-27 · Search concurrency and molecular controls

Check result membership and cardinality without imposing an order on
worker completion. Synchronize the exact-match reproduction at data access
and sample active state inside row filtering. Keep valid full results
distinct from truncation triggered by an extra match. Record original
progress arguments without assuming every consumer interprets negatives
as absolute values.

Count shared stereo groups by type and number across both atoms and axes.
Keep the alternatives for unrepresentable counts and initial convergence
subject to review. A stationary gradient alone cannot distinguish a saddle
from a minimum. Include diagonal linear water as well as collapsed and
displaced starts. For nonbonded terms test initial membership separately
from movement of an existing pair across a cutoff.

## 2026-12-27 · Byte streams and numerical support

Use a separate byte oracle for little-endian primitives. Check the sequence
seen by mixed raw and typed reads after CR lookahead. Keep diagnostic
output separate from successful arithmetic. Inverse Tanimoto distance
is compared with the dot-product formula after each mutation and after
further writes through previously returned storage. Retain the original
signed-zero convention in comparisons.

Use the stored double-precision period to check turn reduction. Execute
the non-progressing constructor only in a time-limited child process.
Keep a finite residue witness and a subtraction identity in ordinary
tests so the suite remains bounded. Retain the measured rounding changes
for review. A bounded reduction does not establish physically meaningful
phase accuracy for angles beyond the precision of the input.

## 2026-12-27 · Distinguish offsets, helper preparation and publication

Treat record offsets as byte offsets within the supplied array. Compare
same-record decodes at zero and nonzero offsets and keep diagnostic
printing separate from actual geometry. Compare packed ring sizes
independently of aromaticity, including modes where a later size pass
can mask an overwrite. Test fresh and prepared inputs separately.

Use an isolated class loader per first-publication check. Hold the
second stream at a defined position while observing an exact row.
Keep the scheduler-dependent two-thread example separate from this
controlled test. Compare the fully published table with a direct call
and a fixed row index, preserving traceability without exempting
reflection-based probes from the call map.

## 2026-12-27 · Search screening, charge balance and coordinate units

Keep the final graph match authoritative. A descriptor filter must not
remove real hits. Exercise cached and generated fingerprints separately,
preserve caller storage and report extra graph work when a bit is
unsafe for screening. Treat charge conservation and a particular
allocation as separate questions. Agreement with another implementation
does not establish conservation. Preserve unsupported typing examples
as limitations. Test molecular angle differences separately from
util.Angle because their half-turn endpoint conventions differ.

## 2026-12-27 · Combined tautomer correction and reproducible challenges

Keep triple-bond electron accounting, the direct reverse step and isotope
capacity together for upstream review. The reverse step alone exposed
invalid products in 32 of 3,714 examples. Changing isotope restoration
alone would miss the direct reverse transition. Track all three findings
individually on the pin. Retain the 46 newly exposed one-way cases in
the scope discussion. Do not infer full tautomer equivalence or update
stored identifiers.

Run ordered witness inputs whenever several assertions can independently
distinguish the proposed behavior. Map iteration order varied between
JVMs on the same JAR. Sort by input label and retain the exact assertion
site check. Use the original Git diff for approval and patch downloads.
For the CR-separated CanonizerUtil source, derive the readable display
from both committed blobs and check all three changed calls.

### 2026-12-27 · Atom editing, canonical parity and hydrogen geometry

Exercise atom edits in the same order as the editor and compare against a
fresh build and actual substructure matches. Separate the list policy from
the placeholder element. A null list preserves an existing wildcard. Treat
carbon valence two as the documented singlet when testing an unchanged edit.
Retain graph-002 as one finding when extending the abnormal valence checks
to explicit H and alternative elements.

Keep known geometric and stereochemical limits visible. Count equivalence
under inversion within the same relative group without merging distinct
absolute configurations. Require both new and lost equivalences to be
reported. Evaluate assembled hydrogens with local length, angle, count and
translation checks. Model angles remain distinct from experimental values.

A thrown exception before the first completed line of fragment extraction
did not satisfy the coverage check for StructureCalculator. Keep the exception
and add separate components, seed order and distance matrix checks over
paths and cycles. No coverage threshold or probe requirement changed.

### 2026-12-27 · Equivalent defects, translations and lookup controls

The new metal fragment cases exercise the same faulty endpoint guard as
graph-003. The isolated correction was identical to the patch already
tracked as PR 290. Keep the extra checks within its existing regression.
Use the same approach for the independent projection grid within
graphedit-003. Do not count extra inputs as separate findings.

Keep the distinction between coordinate-free absolute parity and ordinary
IDCode access. For a coordinate-free decode, null IDCode, encoded coordinates
and Canonizer are documented. For a valid parity request, compare the
absolute parity to a decode with coordinates, retaining the original input.
Sparse enhanced stereo group numbers need collision-free translation on
combination. Rejecting unrepresentable combinations is an explicit candidate
policy requiring maintainer review.

Use deterministic locale assertions as witnesses for name normalization.
Keep simultaneous initialization as a separately reported stress test.
Validate paired control identifiers before staging a review entry. The
first registry check exposed three mislabelled test classes in the alias
metadata. The isolated runs had executed the intended methods in the
correct class. The links were corrected and rechecked before approval.

### 2026-12-27 · PDB assembly and bounded enumeration

Use synthetic PDB records with explicit connectivity and change atom serial
order independently of chemistry. Keep metal-site decisions framed as Java
heuristics. Compare joined, detached and rejoined states with separate
checks for temporary markers. Exercise the hydrogen position checks on
the original and corrected assembly routines.

Track atom correspondence through hydrogen sorting and query conversion.
Earlier helper calculation changed wedge outcomes in exploratory testing.
The proposal follows the existing swap and compression order instead.
Count distinct accepted tautomers when testing a positive limit and warn
only on an actual truncation. Avoid leaking process-wide test settings.
Reflective calls to the nonpublic BondOrders class stay separate from
direct public call coverage. No claim of uniform random shuffling or a
rectangular input precondition is inferred from ArrayUtils.

### 2026-12-27 · Index order and exception evidence

Keep caller indices explicit through MMFF preparation. Test coordinate and
fixed-atom mappings across permutations, in addition to total energy.
Separate functional group identity, occurrence counts and assignment scores.
A hierarchy change can affect stored thresholds even if symmetry improves.

HotSpot omitted the stack of a frequently thrown exception in the formic acid
probe. The correction replay now preserves full traces for that batch. With
full traces globally enabled, the bounds checks caught in the receptor ray
loop exceeded the process limit. Run those docking and cage methods in a
second JVM with normal exception optimization. Require exact test membership
per batch and overall, retaining the existing site checks and timeouts.

### 2026-12-27 · Isolate classifier I/O and exercise public undo

Use a child JVM with its own temporary directory when a public API opens
a fixed relative filename. Reuse the exact candidate library location and
append child coverage when measured. The parent asserts the observed state.
Keep the current input labels and error codes in separate regression cases
from the result of a previous call. A proposed mapping limit requires review.

Send mouse press, release and the undo shortcut through the editor's public
event API. The initial test used protected restoreState, which the public
inventory correctly rejected. Releasing the mouse is part of this sequence
because shortcut events are ignored while the button is held.

### 2026-12-27 · Transformation matches and force-field controls

Keep the transformation preview, match count and actual molecule as distinct
observations. Check a callback on the complete mapping before count-mode
deduplication and stopping. The first proposed filter used product atom
indices and missed valid permutations when applied by itself. Its replacement
uses map numbers. Approval is still needed for the API change.

Keep the signed torsion derivative and the conversion of statistical spline
angles separate. The shared gradient correction is required for the full
Cartesian result. Direct lookup supplies a check on units. Preserve the
fitted seam as observed and leave any change to smoothing for separate review.

The mutation inventory now requires 82 domain and six graph changes.
The first collector run rejected the old count of 70 after the additional
witnesses passed. Retain both the explicit count and exact source checks.

### 2026-12-27 · Drawing environment and upstream controls

Use a headless JVM with dpifactor 1.0 for the JUnit suite, corrected
comparisons and domain mutation witnesses. A local Xft scale of 124/96
and an environment without xrdb reached different Linux display paths.
With xrdb unavailable the 11 drawing tests reproduced the hosted 13 lines
and seven branches in HiDPIHelper.getUIScaleFactor. With xrdb installed
the same tests reached 21 lines and ten branches. At a fixed scale all
eleven passed again, using ten lines and five branches. This change makes
display selection explicit. It does not change upstream source or chemistry.

Keep CO₂ as a separate known difference on the pinned build. The corrected
control expects carbonyl oxygen and neutral charge as in upstream PR 186.
No duplicate proposal was prepared. The pin is unchanged. For alkene and
allene reaction centers derive inversion from terminal permutations and
winding, independently of the canonical identity comparison.

### 2026-12-27 · Fingerprint membership and geometry outputs

Use direct bit inclusion for screening and compare row membership independently
of split order. Duplicated descriptors remain distinct entries. A cap counts
entries already in the collector. The structure source proposal indexes each
available structure, allowing repeated row IDs. Review that policy before adoption.

For a finite positive unscaled RF score, use one as the effective multiplier.
This would affect callers using an untouched output slot to infer absent
geometry data. Record that compatibility question separately from interpolation
accuracy. Exercise parity, drawing and validation as separate observations.
A correct parity alone does not guarantee that validation will accept a drawing.

### 2026-12-27 · Reuse Maven dependencies on hosted jobs

Hosted run 52105201475 reported HTTP 429 while fetching Maven. The
differential job then failed to resolve the dependency plugin during setup.
Use the existing pinned setup-java action to cache Maven's local repository
keyed by the two build recipes. Link the workspace cache path to that
repository on hosted runners only. Leave the exported source, generated
results and comparison outputs outside this cache. Cold starts still
require network access.

### 2026-12-27 · Separate alignment geometry from search behavior

Test torsion and rotation derivatives against analytic displacements and
finite differences. A corrected derivative can change the sequence of
optimizer steps. Keep the earlier trajectory checks unchanged. Record
the two isolated differences and a separate score-based replay alongside
the combined results. Check shape rotation against transformed coordinates
and point directions. At symmetric ties both shape-006 and shape-007
are needed for agreement. An aliphatic point needs a distinct type
identifier. The proposed identifier cannot be read by old decoders.

For common substructure searches, compare selected edges as well as
the matched atoms. A ring closure is an extra edge even if both atoms
are present. Preserve original component indices and test prior results
after a search has failed.

### 2026-12-27 · Require version-specific evidence

Count the second mcs-004 assertion as a related failure. Correct maximum
size does not guarantee that all tied structures were retained. Check
both sites explicitly on unchanged comparisons. The more exhaustive
proposal can take more than eight times as many searches for two
substitutions. Review that cost before accepting the change.

Keep srsearch-004 out of the pinned difference registry. A passing
test on the pin became a failure at the same assertion on two later
revisions. The candidate runner can require this exact failure on those
two revisions only. Its default remains strict. A newly passing result
there requires investigation, as does failure on any other candidate.

### 2026-12-27 · Fragment boundaries and search caches

Determine connected subsets from independent graph edges. Keep the
generator's large production allocation in standalone reproductions and
restore its temporarily reduced preallocation in routine checks. Count
generated pairs with stale fragment length as an additional consequence
of bitarray-001. Require that exact site in the unchanged comparisons.

For no-stereo reaction identity preserve product, direction, multiplicity
and participant order invariance. Rebuilding stored no-stereo lookup
keys is a compatibility cost of the proposed fix. No stored keys were
changed here. Record changed adaptive sampling separately from the
results using database torsions. Add nine targeted source mutations
and require the precise assertion responsible for each detection.

### 2026-12-27 · Field projection and stereogroup ownership

Require an SD property to retain its value under column projection.
Interpret titles and multiline values in context. Keep implicit allene
racemic markers independent of explicit collections and test the parser
and writer together. The combined snapshot needed a manual resolution
in MolfileParser to preserve both the substitution count and allene
state resets. The isolated proposals are unchanged.

For rigid fragments, check relative populations at a known energy
difference and verify complete delivery to the cache independently.
Treat an interrupted or failed export as an error. Previously generated
cache files remain outside the proposed automatic changes.

### Generic products and record throughput

Interpret a maximum of zero as an empty result in the proposed fix.
Negative caps would be rejected. Keep both choices visible for review
because the contract omits those boundaries. Correct the boolean
constructor's documentation according to its longstanding flags without
changing callers' mapping behavior.

Measure cached file reads separately from in-memory parsing and object
copying. Require ordered identity agreement in every run. These trials
provide no estimate of cold disk speed or evidence of a speedup.

### Cold mapping and repeated racemization

Exercise mapping as a first public call and immediately after adding
a mapped atom. Do not let fixture setup populate the neighbor tables
first. Include independently prepared participants as controls.

Check the partition of stereoisomers before and after repeating a
racemate request. Preserving the number of classes alone can miss
changed membership. Keep a separate failure for relative groups in
addition to the stale-helper regression.

### Descriptor graphs, distance weights and isotope handling

Define neighbouring groups by reachability without traversing another
group. Use transitive closure independently of the upstream queue.
For distance medians, retain each API's even-sample convention. Exercise
the unique middle observation separately when the total is odd.

An initial hydrogen placeholder change still gave the wrong handedness
for some mixtures of plain and mass-one hydrogen. Skip caching when a
hydrogen isotope is present and preserve the original masses in the
revised proposal. Keep the ordinary key format. Review the throughput
cost for labelled compounds before adoption.

### Release reports, axis normalization and conformer penalties

Require independently supplied measurement reports in the synthetic
release check. Recompute outputs and validate role and execution inputs.
This closes a substitution gap even for measurements sharing the same
inputs. Report interpretation and reviewer authentication remain open.

Keep the atom and axis members of a relative group together in the
proposed normalization. Retain the earlier axis-only behavior when
constitutional ranks tie. Avoid a speculative change to pharmacophore
sorting after 62 of 351 descriptor identities changed. In the proposed
straight-line penalty, retain the existing x weight for all directions.
The weight and observed trajectory changes require scientific review.

### Matrix conversions, lookup coverage and chemical boundaries

Preserve the separate integer conventions of the matrix and column
accessors. For a rounded column, check nearest integers with saturation.
Reject NaN operands in the proposed approximate comparison and retain
the existing treatment of equal infinities.

Exercise file polling using both a completed lookup and a pending one.
Do not require a particular elapsed time or infer a regression solely
from the timing-dependent coverage count. Retain XML per checkpoint.
Use temporary-directory fields for methods selected by name without
parameters. Run locale-sensitive checks in child JVMs.

Keep functional group definitions explicit. A carbonyl carbon bonded
to a single-bond oxygen includes broader motifs than an isolated acid.
The proposed alcohol correction excludes multiple-bond oxygen without
changing single-bond policies. Retain unresolved overlap as a separate
condition when a zero-length correction has no defined direction.

### Public coverage and numerical compatibility

Expose the overlap of mapped calls and measured entries in project
status. Keep the denominator and provenance visible. No percentage
of the full scientific gate is inferred from this count.

Keep the original fitted chemistry tables on their existing spline
endpoint convention. Evaluate the public mathematical endpoint
equation separately. Leave ambiguous score directions open pending
a decision on ranking semantics. Reversing the order could change
which candidate is selected even when every score stays in range.

### Query valence and irregular arrays

Separate the public inclusion-list valence contract from structural
use of the underlying atom. Applying the public correction to every
caller changed identifier round trips and lost substitutions involving
charged or expanded-valence atoms. Keep those structural calculations
on the existing path. Test exclusions separately.

For irregular Java arrays, use the supplied length of each row as the
independent expectation. Preserve rectangular behavior and expose
the risk to callers that expect padding. Test invalid line widths
with a bounded list that detects lack of progress.

### Generated conformer order and docking comparisons

Check restraints against the generated conformer. The input and
generated atom order can differ after largest-fragment selection and
canonicalization. Preserve the existing MCS argument order while
changing how constraints are mapped. Report sensitivity to fragment
order separately.

Run DockingReferenceTest with the existing ray-loop group in the
challenge runner. The negative receptor image catches array bounds
exceptions for out-of-grid ray samples. Forcing full stack traces
for those expected exceptions caused a timeout. The failure checks
use ordinary JUnit assertion traces in this group.

### Measurements and docking evidence

Derive coverage and mutation totals from explicit measured units in
the release rehearsal. Keep thresholds and eligibility in the reviewed
scope. A surviving mutation and a missing observation are different
outcomes. Synthetic fixtures do not authorize a release.

Use an uncached starting conformer when testing the order of ChemPLP
calls. Report the pure chlorine stretch separately from the coordinated
MMFF calculation on butane. Keep the older mapped-centroid correction
as a prerequisite for backporting the five-coordinate metal proposal.

### 2026-12-27 · Sampling units and histogram limits

Compare paired torsion sectors at each return position within a
shared seed block. A change in the joint distribution can leave both
marginals unchanged. Keep proposal frequencies and geometric checks
separate from claims about converged docking trajectories. Verify the
stored input digests, counts and decisions on ordinary runs and retain
explicit commands for fresh sampling.

Keep automatic range padding separate from caller-specified limits.
Test frequency totals as well as individual assignments. Document
upper-edge and zero-scale choices for review before accepting changes.

### 2026-12-27 · Distinct observations and shared corrections

Keep excluded query positions separate from real target indices.
Check atom order after helper preparation and after each permutation.
Treat an append after statistics evaluation as a second observation
of the existing DoubleArray problem. Require both failures when the
underlying correction is missing. Do the same for the separate stereo,
query and narrow interval controls. Returning the maximum for a rank
of one is a proposed convention requiring upstream review.

### 2026-12-27 · Representation and geometry checks

Use reconstruction and orthogonality to assess small symmetric
eigendecompositions without fixing eigenvector order or basis. For a
two-row shuffle, trace both possible swap schedules and retain row
identity. Keep randomness out of pass criteria. Use JUnit temporary
directory fields so named methods are selectable with no arguments.

Require actual spatial coordinates as well as stereochemical labels
when testing visualization round trips. Check source indices before
pruning ions. Old files with incorrect indices may need regeneration.

### 2026-12-27 · Cyclic stereochemistry and parameter direction

Restrict the first absolute-parity ring corpus to substitutions
without constitutional reflections. Retain rotational stabilizers.
Test graph partitions, local parities and their mapped round trips
separately. A mirror-invariant class can still receive a wrong
molecule-level chirality label. Keep this a development comparison.

Recover the two directed stretch-bend constants by mixed energy
differences and radial gradient projections. Report literal table
coverage separately from molecular witnesses for parameter selection.

### 2026-12-27 · Depiction and flexophore boundaries

Treat WMF crop and mirror changes together. Separate changes each lost
36 cases in which two mistakes compensated. Keep Java2D pixel expectations
and external reader checks separate from byte layout. No native clipboard
or Windows playback claim is made.

Preserve the configured flexophore threshold when optimistic matching
is disabled. For coincident point sets restrict the proposed unit
coverage to complete assignments. The meaning of partial coverage
at zero extent remains undecided. Check singleton coloring independently.

### 2026-12-27 · Mapping and stereochemical identity

Check a mapper's reported score against the assignment actually written.
Keep vetoes and isotope constraints separate from an optimality claim.
Distinguish full assignment equality from the choice of hash function.

Compare canonical partitions separately from whole-molecule chirality.
Restrict the proposed inversion check to isolated saturated rings with
paired ranks. Absolute IDs survived the sweep. A V2000 drawing with
chiral flag zero can change identity when the corrected meso label
affects interpretation of stereo groups. Include this in review.

### 2026-12-27 · Mutation scope, traversal and parameter coverage

Keep the large-ring guard local to mutation generation. Removing it
there exposed an explicit-hydrogen failure even though standalone scaffold
selection can handle larger rings. Preserve mutation proposal order and
weights as controls. Check stale stereo diagnostics against a fresh
helper calculation and compare identity separately.

Expose disconnected-query behavior in the tree walk review because
callers could observe a different exception. Check each MMFF variant
change against a molecular witness and the energy and gradient harmonics.
An abstract callback with no bytecode has no JaCoCo line counter.
Retain its API mapping and exercise it through the concrete caller.

### 2026-12-27 · Odd chains, angular bins and coefficient comparisons

Test molecular achirality and redundancy of the middle stereo marker
independently. Keep the scheduled seven-site comparison separate from
the five-site pull request job.

Use fitted knot locations to define the proposed discrete torsion bins.
Preserve continuous interpolation and the original distance lookup.
Keep the MMFF94s resource byte-identical on the pin. Require the exact
original row before substituting a proposed value in the scratch
comparison. Reject any other change to the sampled tables.

Treat paired missing values as equal in column comparisons. Preserve
the ranked score for nonpositive maxima and the existing sentinel for
empty input. Distinguish parsing a rectangular table from silently
discarding or inserting numeric fields.

### 2026-12-27 · Explicit hydrogen and grouped post-pin regressions

Keep each observed failure site bound to the corresponding unchanged
revision. A single post-pin finding can affect several independent tests.
Require every recorded failure, reject accidental passes and keep the
ordinary candidate path strict. The explicit H isotope regression affects
CIP labels even when parity and canonical identity survive.

Use point identity to track visibility and custom weights across sorting.
Record the compatibility cost of changing a mutable getter to a snapshot.
Exercise equivalent 3D exit assignments independently of graph traversal.

### 2026-12-27 · Tree descriptor compatibility and shape coordinates

Keep spherical cap correction separate from tree traversal and matching.
The correction changes 26 of 28 sampled PTree encodings. Propose a PTree
version change and a rebuild of stored descriptors. The 28 PharmGraph
identities were unchanged. A wider production survey remains open.

Test shifts relative to atom references in both principal-axis paths.
Preserve custom sphere heights and verify independent copies. Record
the previously observed orientation fallback separately from offset loss.

### 2026-12-27 · Serialization boundaries

Preserve the OCL root lone-pair convention where the format leaves room
for interpretation. Exercise coordinated stereocenters under both parser
and writer changes before recommending deployment. Check property names
against structure IDs, JSON numbers under multiple locales and table
widths independently. Compare all four stored CCD captures, retaining
the raw digests even where generated coordinates can vary.

### 2026-12-27 · Text stability and scientific exceptions

Separate molecular identity, first spelling, rewrite stability and atom
permutation in canonical SMILES comparisons. Record migration impact even
when an equivalent structure is recovered. Preserve the failure locations
of unrelated tests when extending the correction suite.

In the synthetic review packet, distinguish an exception from a resolution
by testing the observed result against an independent expected result.
Use distinct named inputs for the reproduction and control. Replay only
the prespecified deterministic projections, retaining the raw run hashes.

### 2026-12-27 · Geometry, hydrogen identity and measurement evidence

Test synthon orientation independently of stereo transfer across a new bond
and closure within the same graph. Record changes to cached identities.
Keep the strict triangle cap as a review proposal with the measured loss
of an exact match. Distinguish failed fingerprints from valid zero vectors
and count explicit H only once across mixed representations.

Use an ordered reserved corpus with explicit rejection outcomes in the
synthetic rehearsal. Check work, warmup and result identity per benchmark
fork. Exercise a bounded paired binary statistic with a conservative
family error bound. These fixtures confer no release approval.

### 2026-12-27 · Access paths and serialization

Classify the full declaring type chain and distinguish inherited members.
Keep every public member in the inventory. Exercise four inherited
methods through a real caller. Inspect CDX tags and references directly
so that a matching reader error cannot mask a writer error. Keep geometry,
property, neighbourhood and optimisation proposals separately reviewable.
For stochastic loop coverage add an input with a deterministic convergence
path while preserving the earlier random case.

### 2026-12-27 · Composition overlap and higher bond orders

Audit development overlap with the CCD split using heavy-element
composition and original multiplicities. Preserve all reserved rows and
report overlap separately. Composition does not identify a structure.

Use independently written binary and XML inputs to separate bond reader
and writer behavior. Preserve existing unsupported fractional handling.
Record full-name aliases for descriptor routing and the dependency on
upstream #242 for quaternion normalization. Separate rotation derivatives
from the Cartesian chain rule applied downstream.

### 2026-12-27 · Partial corrections in a shared assertion sequence

Check the first failing assertion for each combination of the rotation
and [carbonyl derivative](acceptor-gradient.md) proposals. The earlier
rotation assertion can mask the derivative error. Retain two independent
Cartesian regressions and keep the original observations on the pin.
The public derivative is tested directly. No optimizer impact is assumed.

### 2026-12-27 · Signature visibility

Separate the visibility of a declaring type from that of its parameters
and return type. Record both sides of erased signatures. A client can
consume a restricted result as Object or pass a public subtype, so keep
these declarations in the denominator. Classify external types separately
and reject unknown packages until the mapping has been reviewed.

Keep the full three-return comparison exploratory. The two compounds
share seeds and gave the same ordered sector triples. Count the 8,192
blocks once. Preserve the original margins, hypotheses and raw digests.

Use the pinned JAR to identify upstream owners in the Java test index.
The existing check for methods without a mapped call caught the omitted
Smile package. Preserve that check and the separate source-ID check.

### 2026-12-27 · Comparing canonical atom maps

Compose input-to-canonical maps within each observed identity class.
Require the relative map to carry each halogen with its carbon. Account
for rotational stabilizers in rings and permit either ordering of
identical arms on odd chains. Keep these secondary checks on retained
captures separate from the original identity and parity oracle.

Retain isotope multiplicity when counting identities by formula on
bridged graphs. Use a cycle polynomial independent of the partition
implementation and verify the neutral hydrogen sum on each record.
These exploratory checks run from the study documents on retained
captures and do not change the gate or its acceptance thresholds.

Record the package-level graph and identity fixture separately. A helper
comparison with synthetic ranks, a generated enum method or a constructor
call provides limited evidence. Keep the full API denominator intact.

### 2026-12-27 · Regular tests for sparse models and joined rings

Include the public SVR and ring probes in routine validation. Keep the
package-private fixture separate. Exercise both measurement and error
behavior and leave model selection outside the regression assertions.
Distinguish generated enum valueOf(String) from ordinary overloads by
descriptor in the dispatch report. Retain all of them in the denominator.
Add the field-level release rehearsal to the ordinary verification suite.
No status or trust boundary changes.

## 2026-12-27 · Docking reference and precision controls

Require the lowest valid docking reference across all requested results.
Include a lower fourth result so a two-item special case cannot pass.
Keep Java library delegation checks separate from independent Pascal and
distance identities. Preserve matched missing entries when testing array
comparisons. Scalar NaN and equality semantics are checked separately.

Run native refinement with the existing docking group under normal JVM
exception optimization. The initial simultaneous pin and combined replays
both exceeded 120 seconds while full traces were forced through the ray
loop. The grouped replay retained every selection and the same per-process
timeout. Each observed error still has to match its recorded test site.

## 2026-12-27 · Remapping and numerical range

Test the reaction mapper's temporary state and remapping together.
Reserve identifiers on untouched manual sites. Do not infer constraints
on partly matched manual pairs. Keep no-match inputs as controls.
Check both oxygen assignments after isotope substitution and test the
metadata and radial interaction separately. Retain exact sample variance
anchors for both large common offsets and large opposite signs. The latter
reject a correction that simply squares differences from the first value.

## 2026-12-27 · External CDX records and numerical assertions

Use independent byte records for signed values. Test coordinates before
any canonical identity request that might repair them. Check original
atom indices and node ownership after subset sorting, centering and
merging. Preserve the old pin when a later correction needs a merged
centering change. Separate the return value of a root solver from its
iteration-limit diagnostic. Require independent entropy and support
calculations for mixed sparse and dense probabilities.

## 2026-12-27 · Reflection records and deeper sampling

Prioritize geometry, count and order when an irregular reflected set
cannot be encoded as a compact half-set. Document the individual flag
limitation. Keep dependent pseudoasymmetric labels separate from raw
parities. Use the same paired seed for ten return slots and retain early
exhaustion as a state. No per-pose independence is assumed. Preserve the
400 predeclared contrasts and their family error budget across replays.

## 2026-12-27 · Split membership and reproducible boundary checks

Check cross-partition family and byte overlap even when IDs differ.
Allow related examples on the same side. Keep grouping methodology
and its assessment with the independent scope reviewer. Keep routine
CI memory bounded by measuring the actual integer index computation
on a separately loaded class. Preserve full-size runs as independent
checks of that instrumentation. Keep the empirical hydrazone typing
proposal under review given the cross-tool disagreement.

## 2026-12-27 · Ring geometry and fragment evidence

Measure closing length and signed turn independently of toolkit parity.
Keep the near-linear validity criterion separate from the ring drawing
fix. Use mapped sites for fragment query constraints, an independent
substring census for path counts and signed comparisons for zero-valued
scores. Retain the global size denominator when counting both sides
of a bridge in the presence of spectator components. Validate connected
inputs separately.

## 2026-12-27 · Search completeness and measurement evidence

Check distinct maximal structures independently of the number of
embeddings. Count the work added by retaining pending subsets and
preserve repeat access to enumeration. Use the localized bond swap
as an independent test of MMFF symmetry. Keep the coefficient proposal
separate from the unchanged Java observation. Require benchmark
checksums, strict JSON types, feasible sequential timings and an
untimed reconstruction of the verified outputs. Keep older reports
as historical records of the earlier driver revision.

## 2026-12-27 · Fragment masks, axis repair and directional scores

Compare connected atom sets in the prepared input order. Separate
documentation corrections from changes to returned sets. Require
allene repair to respect wedges owned by adjacent stereocentres and
retain a no-spare-bond case. Use Cartesian differences of the actual
normalized score to challenge gradients. Keep undefined directions
separate from smooth derivatives. The one-neighbour acceptor proposal
also changes the earlier branch control on the corrected copy only.

## 2026-12-27 · Parser detection, extraction and shared assertions

Use independent amine matches to establish the direction of SMARTS
differences. Track reaction reclassification as part of that proposal.
Keep the null-returning extraction stub distinct from a failure to copy
bond metadata. Retain the original failure in the shared acceptor
control when both defects remain. Check the second site only after the
one-neighbour fix has been applied. Never count a second failure in
a method that stops at its first assertion.

## 2026-12-27 · Preserving paired development results

Keep the per-seed ordering of all ten positions including exhausted
slots so the statistical decisions can be checked without the local
coordinate captures. Check the geometry separately against those
captures. Replaying a generator stop condition or choosing extra seeds
to challenge retry limits is exploratory work. It does not add to the
number of independent blocks or change the prespecified comparison.
Keep the held-out CCD partition outside the development rerun.

## 2026-12-27 · Interpreting conformer sectors

Separate the returned sector, the actual angle, and the recorded
failure counter. Within-sector changes can preserve all categorical
comparisons. Replay the index draws from the fixed COD weights with
a separate implementation and challenge the interpolation and boundary
rules. This is a post-hoc engineering check on the two development
compounds. Do not infer equivalence of coordinate distributions or
absence of collision handling from it.

## 2026-12-27 · Review order and interacting parser changes

Order drafts by estimated impact with a reversible sort. Store the
rating by draft identifier and patch commit in the local review app.
Leave new or changed patches visibly unrated until triage. Keep the
rating separate from approval, publication, confidence and the Java
gate. No internal rating belongs in an upstream PR.

Require a recorded merge of smiles-011 before approving smiles-010.
Recognizing the list alone exposes an extra match when an attached H
is discarded. Limit the correction to representable minima. Preserve
the known four-H observations for a separate representation decision.

Report angular differences as well as discrete conformer sectors.
The same sector can include torsions separated by 48 degrees.

## 2026-12-27 · Pool related unsubmitted corrections

Use a single approval when the fixes address a common behavior and
their examples pass together. Retain per-finding evidence, original
links and standalone regression identities. Provide a short summary
and one numbered section per fix, including individual reproductions
and results. Keep unrelated decisions separate. Never carry approvals
over to a new patch. The [group register](review-groups.md) records
the first consolidation and the publication hold on molfile-003.

## 2026-12-27 · Separate confidence from impact

Use the [confidence rubric](review-calibration.md#confidence-audit-after-pr-299)
for internal review. The highest severity and weakest confidence
determine a combined draft’s position. Retain each member’s rationale,
exposure and compatibility risk. Keep grades outside published text
and approval inputs. A high grade does not override a conflict hold.

## 2026-12-29 · Missing configuration and review compatibility

Compare a chain with one unknown center using the set of its fully
assigned reversal classes. Test the partition independently against each
tool. Preserve all pin observations. See [odd chains](odd-chains.md).

Check the current upstream base, overlapping pairs and both integration
orders before releasing revised drafts. Pool related fixes when the
behavior can be reviewed together. Preserve approved revisions and
rebind internal ratings on revision changes. Resolve the allene overlap
in the unsubmitted draft and keep the [PR 280 hold](review-groups.md)
until the upstream result can be reviewed.

Use reversal orbits of partial words for even chains. Preserve the
mask of unassigned sites under relabelling. A single unmarked site is
distinguishable from either assigned orientation. Keep the reviewed
scope limited to the chemistry generated by the [chain test](stereo-chains.md).

Require the integrated tree to be unchanged by regrouping. When a grouped
numerical example changes, derive and document the combined expectation
as for [spline residuals](review-groups.md#second-grouping-on-december-29).

## 2026-12-29 · File ownership

Distinguish file overloads from borrowed readers. Observe the descriptor
on Linux before garbage collection and pair this with checks on the
next line in a supplied reader. Include the molfile and RXN paths in
one unapproved [review group](review-groups.md#file-ownership).

## 2026-12-29 · Reaction records, delocalization and paired geometry

Retain an independent file-level nitro check alongside graph-level
charge expectations. The synthetic MOL2 comparison distinguishes
delocalized from already localized inputs. Treat repeated resolver
use separately from charge assignment. Keep registry edits, reaction
side matching and coordinate decoding separate because their callers
and compatibility risks differ. Retain a single decision for the two
order errors in reaction matching.

Assess the continuous geometry of the archived development stream
under both pentane end correspondences. Restrict the substitution
analysis to already identified differing pairs. The original
categorical comparisons and stopping criteria are unchanged.

## 2026-12-29 · Public calls and review granularity

Follow private test helpers and local subclasses when resolving calls.
Only public upstream members can contribute to the public call map.
The protected constructor and three protected accessors used to set
up fragment placement stay outside that numerator. Retain the original
inventory check for orphan and nonpublic declarations.

Combine proposals that repair the same caller contract, even across
two search engines. Keep exact reaction identity separate from worker
lifetime. Check the current approval queue before composing a group
and again at installation. Preserve the highest impact and the weakest
member confidence. A matching source tree permits reuse of the combined
Java run, with isolated checks still required per proposal.

## 2026-12-29 · ODE records and Gaussian overlaps

Group row advancement and structure column selection because both
determine the record returned by the ODE parser. Retain the associated
column index compatibility warning. Use one overlap table proposal and
distinguish the undocumented support range from the demonstrated
exceptions. Keep the receptor point decoder and aliphatic rotation
as additional consequences of shape-002 and ppoint-003. Only the
former correction was present in the comparison release.

## 2026-12-29 · Execution evidence and graph order

Use the same checks for local evidence and extracted hosted reports.
Allow differing JVM vendor banners with matching compiler versions.
Recompute coverage from the artifact and preserve the local report.
A receipt check establishes internal consistency only. It cannot
serve as reviewer approval or open the port gate.

Run ReceptorGridTest in the existing separate ray batch. Sampling
showed repeated exception allocation under full stack capture inside
the buriedness loop. Retain the 120 second limit and the same result
checks. Keep all four proposals separate because they concern receptor
occupancy, plane selection, ring traversal and list filtering. Each
incorporates the related variants for its contract.

## 2026-12-29 · Reference graphs and search contracts

Use an independent shortest-path calculation on the development CCD
projection. Report timeouts separately and keep the bounded enumeration
limitation visible. Add the real 0GX example to ring-004 without
opening a second proposal. Record automap-001 at S2-A. Retain S2-B
for search-009 and ppnode-009 because the fallback contract and the
frequency of very large nodes are uncertain.

## 2026-12-29 · Shape records and reaction space

Rate the wrong reconstructed stereoisomer and missing reaction
participants S3-A. Keep conformer generation settings separate
from descriptor encoding because their compatibility risks differ.
Keep the library sampling policy under S3-B review. A finite preview
can be shorter than requested. Group the role, initialization and
sampling changes behind a single chemical space example with three
modes. Use a separate temporary working directory for each run.
Maintain legacy format checks for shape records. No correction to a
writer can restore an atom permutation already lost in saved data.

Predefine a family of 1,568 paired comparisons for three rotors.
Count exhaustion as an outcome at every slot to avoid selecting for
longer surviving trajectories. Keep these results outside the release
decision until collection, replay and review are complete.

## 2026-12-29 · Dense histograms and review checks

Keep the dense histogram extension separate because it changes
reader compatibility. The previous six-bit count cannot encode
64 occupied bins. Preserve the original representation for 1–63.
Mark the new range explicitly. Older readers reject the extended
records, so versioning or coordinated deployment requires upstream
review. Keep equality and hashing in a separate pooled proposal.

For the batch merge check compare both direct pair trees and both
upstream-based trees in addition to reversed full integrations.
Test the case where Git succeeds with different contents. Preserve
the separate publication check and the hold on molfile-003.

## 2026-12-29 · Pool related corrections before review

Test the off-origin derivative with the torsion axis and rotation
center corrections in place. Group those changes with the score
and gradient so their numerical effect can be reviewed together.
Group the two automatic conformer limits and the two descriptor
failure checks separately. Preserve each handler's existing fallback.
Keep independently testable changes on unrelated paths separate.

## 2026-12-29 · Shuffled validation and file ownership

Use invariants that hold for every shuffle in leave-multiple-out
validation. Require disjoint complementary subsets and compare the
prediction and scoring paths on analytically known values. Review
the PLS changes together because the factor selector calls the older
validator. Retain lower-level controls on ordinary predictions.

Resolve the overlapping compressed filename edits in the proposed
mmCIF file overload before checking the queue. Preserve ownership of
caller-supplied readers. Test the uppercase suffix under Turkish locale.

## 2026-12-29 · Process boundaries and pooled proposals

Run processor-count and command-line checks in bounded children. Check
the premises of those calls with direct parent-side controls. The API map
must still reject a new suite with no resolved call. The parent JaCoCo
report does not establish entry in the child JVM.

Require each example to retain its isolated result in a proposed group.
An exception can be the expected corrected result for a truncated stream.
Require the named EOFException on that branch. Reword claims about
unchanged energy where a second correction changes the potential.

## 2026-12-29 · First-choice selection and identity

Separate the exact bit position oracle from the comparison using OCL
fingerprints. Count only unique first choices outside the declared
margin. Keep exclusions in the denominator report. For inherited
identity hashes, check method ownership on the reference. A collision
between identity hashes must not decide whether a test passes.

## 2026-12-29 · Mirror identity and stereo persistence

Use an ordered pair of rooted branches to predict the number of unique
tetrahedral assignments and the fixed points under reflection. Test both
the identity partition and the stereo information after decoding. The
first candidate had the correct partition but introduced relative groups.
Check a separate chiral component to distinguish fragment-local from
whole-input assumptions. Keep the complete sweep outside the fast tests
and record its hashes separately.

## 2026-12-29 · Preserve exception location checks

During instrumentation of 2,757 cases, the expected exception in
StructurePathsTest.exampleMatrix had no frames. Reading its first frame
failed. HotSpot can omit traces for frequently thrown exceptions. Run the
tests that inspect stack frames in a separate JVM with
`-XX:-OmitStackTraceInFastThrow`, as in the correction checks. Keep
the default optimization for the ray loops. Remove previous XML results,
combine reports from both forks and require the complete inventory of
methods as before. Both normal and instrumented runs then passed without
changing the expected frame or any scientific assertion.

## 2026-12-29 · Legacy directories and slow batch checks

Use relocation of linked records as an independent metamorphic property.
Limit the proposed offset change to fixed one-word parents. A synthetic
directory demonstrates an internal inconsistency but cannot certify the
vendor layout. Keep this case at B confidence until checked with a
representative archive.

Run the long MCS and fragment probes outside the default test scan. The
original polling delay and per-worker allocation are part of this evidence.
Keep normal timing and production allocation intact. Report the standalone
MCS case alongside the dashboard without adding it to fast-suite totals.

## 2026-12-29 · Headless clipboard and fragment evidence

Capture the graph passed by the real Copy Molecules action using an
isolated clipboard handler. Require order, mapping, isotope, charge,
connectivity and relative coordinates. Keep desktop serialization as a
separate untested boundary. Combine copy and initialization fixes within
JChemistryView. Keep JStructureView cache invalidation independently
reviewable because it changes when listeners receive an event.

Exercise cancellation with an already stopped controller and an expired
deadline. Check a fresh cache, retry, and public generator outcome. Keep
the archive inventory separate from scientific geometry expectations.

## 2026-12-29 · Pooling and queue completion

Recheck all individual examples after combining changes, including
previously pooled work. Preserve the earlier group links and every
member rating. Use the highest member severity and the least certain
confidence for the combined review. A clean merge alone gives no
assurance about a numerical result.

Model a producer closing an empty queue directly after the first poll.
Trap an unexpected repeat instead of making the routine test depend
on a scheduler timeout. Keep the actual waiting thread trials separate.

## 2026-12-29 · Parameter persistence and external inputs

Keep a legacy record without a power setting distinct from one that
specifies zero. A model trained on transformed data must make predictions
in the same units through all public overloads. Pair the signed Box–Cox
change with its PLS caller. Record the nonunique inverse for signed
magnitudes at and below one. Retain the existing PLS settings test on
the pin and invert its centering assertion only for the correction run.

Use separate class loaders for resource path tests. Construct the tables
in a temporary directory and select the path before initialization.
A failed parse must not be mistaken for a successful cached read.

## 2026-12-29 · Independent identities and changes to fitted models

Count parity permutations, unique chemical identities and validation
failures separately. Restore any omitted mirrors before checking the
expected orbit set. For model data track original row IDs separately
from the numerical response. A correct value attached to another
record fails the identity check.

Keep changes to training objectives or split order separately reviewable
from changes to diagnostics. Correcting the split calculation changed
all 100 larger fits in the seeded comparison. The diagnostics and
defaults each preserved all 200 explicit prediction arrays. See the
[forest checks](tree-forests.md).

## 2026-12-29 · Multiple witnesses and transfer formats

Keep additional failures of the same missing stereo choice under
enumeration-004. Count the proposal once, retain every regression and
preserve the earlier results by revision. Do not infer a missing
configuration solely from duplicate canonical identities.

A byte field with a one-byte length cannot represent a record longer
than 255 bytes. Decline that representation rather than silently discard
enhanced stereo or catalyst metadata. Exercise the alternate encodings
and the classic writer failure path on an in-memory adapter. Native
application behavior still needs separate evidence.

## 2026-12-29 · Impact relative to a demonstrated input

Treat wrong cross-validation scores and flexible-alignment gradients
as S2 when the saved molecular record is unchanged. Retain A for the
reproduced failures. For a silent wrong drawing from a local file path
retain S3 with B confidence because the public method does not specify
escaping rules. Include the adjacent-record stream fix in the same
parser review. Do not treat test counts or clean merges as evidence
of scientific validity.

## 2026-12-29 · Statistical power and charge comparisons

The synthetic release rehearsal must check the error bound of the
reviewed design even if the observed difference is zero. Set the power
target in the independently reviewed scope. Preserve the proportional
margin when testing a larger schedule. Retain the earlier example as
a failing design. The rehearsal cannot establish actual seed independence.

Separate formal and partial charge conservation from atom typing agreement
and input permutation. Keep untyped inputs and shared discrepancies in
the [ion report](ccd-mmff.md). Require a nonzero exit for residuals.
Do not change a supplied charge, delete H or reclassify a failure as a
pass to match another toolkit.

## 2026-12-29 · Editor review and draft integrity

Check mapped positions as well as CIP assignments whenever fragment
and combined molecule helper states can differ. Preserve the failing
original revision for review and require new evidence for the replacement.
A passing combined check conveys no approval.

Keep reviewed diffs byte-exact. Git may use longer abbreviated object
names as the repository grows. Reproduce both context lengths from
the same commit with the recorded abbreviation length and preserve
line endings. Reject any other discrepancy.

## 2026-12-29 · Reconstructing poses and dense histograms

Test restoration to the original frame separately from signed volume
and atom identity. A correct encoded graph can still be rotated on
decoding. Distinguish a proposal's direct effect from a second correction
required for restoration. Keep the wire-format decision separate from
the rotation correction.

Test each reader against each writer, including old dense byte streams.
Report silent changes separately from rejected records. Never infer
compatibility from a shared version label.

## 2026-12-29 · Keep localized and sanitized comparisons separate

Record the default comparison even when the external toolkit reassigns
bond orders. A second, explicitly labeled comparison can preserve the
localized graph before the force-field calculation. Check the bond
orders and atom charges before using this second result. Compare the
two runs against identical Java captures. A successful fixed-input
comparison must never supersede a residual on the default path.

Pool complementary corrections when individual changes leave different
failures of the same contract. Demonstrate the combined effect with
controls for both parts. Preserve individual ratings and reproductions.

## 2026-12-29 · Isolated processes and mirrored trees

Preserve isolated Java processes for tests of file generation, character
sets and locale settings. When measuring coverage, forward only the
project JaCoCo argument to the Java worker. Verify the same selection
both with and without the agent. A higher entry count can reflect
improved observation of existing tests.

For nested ligand permutations, predict classes by reducing the ordered
branches from the leaves inward. Check global mirror identity separately
from mapped parity. Canonical encodings from two toolkits need only
induce the same partition.

## 2026-12-29 · Relative stereochemistry and review scope

Count each direction of a relative group inversion in the measurement,
and keep all such measurements attached to one open question. Check
the stereocenter flags at both ends and compare fresh and warmed
canonicalization before interpreting a mismatch.

Pool related changes when the examples, controls and source tree
survive regrouping. Keep regression tree split selection separate from
trainer defaults and forest reporting. Correcting the split criterion
can alter a trained model, so prediction stability checks for the
other changes have a narrower scope.

## 2026-12-29 · Interoperability and measured identity

Exercise old writers against corrected readers and the reverse when
reviewing persistence fixes. Separate readability, retained information
and safe subsequent edits. Document any need to regenerate records or
coordinate versions in the review app. Scores from deliberately dense
synthetic histograms do not measure production prevalence.

Measure stereo identity by checking the partition within every timed
panel, including contrasts for geometry and isotope. This leaves
exact encoding compatibility to the reference observations. Protocol v3
has its own report binding. Replay older reports at the matching commit.

## 2026-12-29 · Interactions within a single input

Test the intersection of related changes on the same molecule or
record in addition to separate examples. A clean source merge does
not exclude a behavior change. Hold a proposal with a known unsafe
interaction pending correction and direct review. Keep extensions
to the same missing state under the existing finding. Any changed
revision must still receive its own approval.

For cyclic ligands reverse the marker at each substituted site when
traversing that arm in the opposite direction. Keep the expected edge
count for the default acyclic Java probe. Explicitly opt into a graph
with two cycles for this series.

## 2026-12-29 · Masked copies and migration

When a bounds fix turns a failed extraction into a returned molecule,
check the configuration and the selected endpoints on that molecule.
Ship the mask and omitted-wedge changes together. In 3D fragment
storage, compare both stored identity and identity recomputed after
decoding. Retain the existing path for flat wedge and crossed-bond
drawings after two broader changes altered stereo.

Keep independent tests for matching current data and matching
stored keys across generations. A key correction that passes all
same-version searches may still require a coordinated rebuild.

## 2026-12-29 · Movable count and target order

Use stable mapped endpoints to test both cold and previously requested
movable counts. Invalidation alone doubled the number of false hits.
Keep the matching correction and per-atom state changes together.
Check plain as well as typed input on reused destinations. Clearing
a previously deleted slot must also remove its annotations, flags and
partial charge before another atom is copied into it.

## 2026-12-29 · Behavior dependencies between independently merging changes

Preserve separate reviews for reaction key migration and for missing
reactant fingerprints. Gate approval of the worker changes on both
merges. A cap can turn either existing false positive into the only
returned row. Keep progress, status, interruption and cap examples
in separate sections and retain their individual confidence grades.

Pool mutation swaps with post-edit stereo repair. For copied point
sets, carry weights and parent indices through selection, ordering and
destination reuse. Leave the compact representation separate because
its record layout can be corrected independently. A parser problem
that predates enumeration remains its own proposal. Check a plain
alternative alongside a restricted one before enabling fragment mode.

Count common seeds once across molecules and traversals. Check sets
of allowed configurations independently from equality of encodings.
Do not infer configuration loss from the number of distinct IDCodes.

## 2026-12-29 · Sample locations and angular representations

Keep estimated and supplied centres distinct. The residual correction
applies to sample estimates. Pair it with the variance correction and
verify Pearson coefficients on the original unscaled observations.
Test actual Git merges and confirm the target overload by source
comparison when adjacent methods have identical loops.

Check docking moves against signed geometry and contact scores before
classifying an angle as wrong. A representation outside the principal
range can describe exactly the same physical configuration.

## 2026-12-29 · Destination reuse and missing fields

Exercise inherited destination copies on smaller and larger targets
as well as at fixed size. Check the whole visible range and reset the
destination afterwards to expose shared masks. Preserve the existing
typed constructor and base constructor distinction.

Pair the mmCIF first-item correction with missing date handling.
A parser that starts reading a previously skipped line can expose
a new failure even on a previously accepted record. Distinguish
an omitted column from an explicit unknown value. Preserve uncertainty
when a numeric replacement does not follow from the format.

## 2026-12-29 · Count rows and structures separately

Count distinct matching IDs against a row limit. Preserve each entry in
structure-level collection. The selection contract is a review choice
for directly constructed trees, so this supplement lowers the group
to confidence C. No extra defect was counted for the interaction.

Hold SMARTS automatic detection even when all representable neutral
examples pass. Keep the MOL2 sign and width fixes together and include
the multi-record selection changes so the round trip can be checked.

Keep the mirrored torsion frequency screen separate from compatibility
tests. The official model has distinct rows for the two configurations.
Removal of an explicit inverse is a diagnostic on a temporary copy only.
No empirical data, tolerance or acceptance status was changed.

## 2026-12-29 · Pose ownership and extraction prerequisites

Check the coordinate identity of the conformer and its siblings when
neighbours are first prepared. Preserve the live pose where order is
stable. Limit detachment to order changes and document the constraint
index boundary. Leave query fragments and graphs edited after capture
outside this candidate.

Require PR 292 before ligand extraction changes. A newly reachable
copy path can silently lose triples. Preserve the related atom-order
corrections as one proposal and pin the prerequisite to its tracked
revision. Keep row selection, reshaping and signed conversion together.
Check a merged source tree whenever multiple drafts change one class.
Separate classpath overlays would test only the first class.

Use the pattern detectors as label and indexing tests. Separate their
literal catalog and ring-count conventions from predictive claims.
Retain deliberate paired missing value differences for review.

## 2026-12-29 · Count redundant walks and preserve failed remaps

Use neighbour reads for a repeatable ring traversal cost check. Keep the
deadline diagnostic separate and report unresolved inputs. A shorter
search cannot establish completeness of the capped ring collection.

Check failed remapping twice on the same reaction. Pool changes to label
capacity with product registration and deferred insertion. Keep file
logging and the last-result policy independently reviewable. Require a
single jar when a child resolves classes from their code source.

## 2026-12-29 · Relative configuration orbits and stored torsion inputs

Require independent group reversal, group renaming and end exchange
where applicable. Check for both splits and collisions against the
orbits. Keep OR membership, equal rank handling and parity order together
because the two partial combinations expose additional failures.
Retain the original ID transition as a compatibility risk.

For the mirror comparison, vary a single model entry in an isolated
process. Require every unaffected pose to match the original bytes.
Keep results from altered model inputs separate from gate evidence.

## December 29 · Review delayed layout and point identity across operations

Check editor state before and after the first paint. Include the immediate
undo correction in the layout draft because the earlier combination loses
reaction sides. Pair MMFF water preparation with report numbering to test
the rows exposed by corrected preparation. Keep docking derivatives separate.
Track asymmetric COD key availability as a model question. No reference
inputs, tolerances or scientific defaults have been changed.

## December 29 · Compare release packets with independent records

Require separately supplied current input hashes, calls per test and
witnesses per mutant in the synthetic consistency check. Totals alone
can hide loss of a witness. Ignore order within each list while requiring
unique entries and explicit empty lists for indirect tests and survivors.
Authentication and the production release path remain outstanding.

## December 29 · Review nested stereo groups with mirror selection

Pool canonical-group-010 and chirality-005 because changing the choice
of mirror partners affects group normalization. Keep the new revision
on hold when a larger probe identifies newly unstable keys, even if
the aggregate count improves. Count the external alkene and MMFF94
benchmark panels separately from fast-suite coverage. Do not use the
variable timing results as a performance target.

## December 29 · Preserve normal dispatch and test known centres first

Resolve stereocentre ties before allowing non-stereogenic wedges to
influence ranking. Retain a full second pass because suppressing it
lost legitimate stereoheterotopic distinctions. Require the new patch
to pass the larger comparison separately and in the combined tree.
Record observed receivers, exceptional calls and inferred bodies
separately from direct method counters. No issue was closed by these
checks.

## December 29 · Separate move selection from rotation composition

Use each seed once for the eight-step frequency screen. Keep a repeat
capture solely for reproduction. Reported geometry and PLP scores can
agree with an incorrectly composed rotation. Retain that distinction
and report the follow-up on alignment-002 separately. Do not treat
a fix on a newer tree as a passing reference on the pin.

Observe callbacks on other threads only when the selected test has an
isolated JVM. Preserve the symbolic interface and all unmapped events.
No indirect body enters the public method numerator.

## December 29 · Distinguish search and graph evidence

Keep the stationary and quadratic acceptance traces separate from
docking accuracy. Count independent search mutations outside the normal
137-mutant suite. For exact constitutional classes, bind every assignment
to an orbit and compare mapped hydrogens. Count reversed captures as
replays. Synthetic assignments do not substitute for independently
sourced structures, reserved data or reviewer decisions.

## December 29 · Pair attributed calls with individual test execution

Preserve the static map and original suite-wide counters. Report paired
test hits in both orders separately. A direct entry marker in a smaller
diagnostic process does not earn additional gate credit. Bind bridge
comparison to the complete input capture, then check decoded graphs
against all assignments. Use an unsplittable feature matrix for the
empty out-of-bag branch so no seed search determines its coverage.

## December 29 · Capture child processes and command-line protocols separately

Include child data only in the window that produced it. Keep command-line
programs separate from JUnit and require identical targeted hits on replay.
Report order-dependent launches, unmatched references and supplementary
entry markers explicitly. A match alone never establishes a checked result.

## December 29 · Treat capped and uncapped cycle searches separately

Compare the full ordered Java lists for every previously completed
development input. Use the temporary backtracking guard to examine
the remaining structures, and retain every earlier timeout. Check
distance-preserving cycles independently by two graph algorithms.
Report a missing cycle at the documented collection threshold as a
limit of the measurement. Positive controls for method entry must also
check the result, ownership or relevant numeric boundary.

## December 29 · Attribute process launches and check written stereo

Retain the caller, command entry point and child-specific execution
data when tracing forked tests. Keep these supplemental matches out of
the static coverage count. Use symbolic paths to select additional
tests and require an observable chemical result for each route.
Read the written directional bonds directly and compare stereo at
each mapped site. Re-reading an identifier alone can hide an exchanged
meso pair or inconsistent directions on the two arms of a ring.

## December 30 · Separate reconstruction from numerical rank choice

Check the decomposition using reconstruction, orthogonality and singular
values. Exercise back substitution before applying any numerical cutoff
and again after applying one explicitly as a caller. Retain both results.
Reject a candidate that breaks previously passing raw solves in this
panel. Include the repeated-column counterexample to the first draft
and the near-zero independent direction lost by a wider guard. Record
the unresolved limits of nearly singular solves separately.

## December 30 · Separate CDX type codes from rendering and geometry

Check the serialized OR code against the CDX enumeration, the full
node properties and an independent reader. Keep that focused proposal
separate from the pending coordinate scaling review. Type compatibility
can be decided without deciding which low coordinate bits should change.
The radical observation belongs to the already submitted atom field
proposal. Preserve its approved text and revision.

For bond recovery, compare supplied and inferred connectivity separately.
Keep the regular ortho ring counterexample alongside the development
records. A change favoring the higher oxidation score also changed a
distorted diol control. Retain the unresolved order dependence for
scientific review without changing the scoring rule.

## 2026-12-30 · Paired paths and cold execution

Keep path diagnostics separate from the prespecified three-rotor
slot screen. Compare ordered sequences and sets before comparing
geometry within a sector. Treat the two strategies as paired because
the same seeds are used. Distances across one chain are descriptive.
No physical population claim or tolerance change follows from them.

Keep fresh JVM observations separate from attribution in shared
test runs. Table creation in a fresh process clarifies cache behavior
without adding a stable hit to the shared test window.

For the fixed NCI development set, read atom symbols, formal charges,
branches, closure labels and written bond orders directly. Compare
with the three raw readers before interpreting valence differences.
Limit this supplementary check to the observed SMILES subset. Retain
the eight open cases and leave all raw molecule data local.

## 2026-12-30 · Canonical replay on the NCI development set

Check the written graph before classifying any bond order differences
after decoding. Validate canonical index maps and endpoint uniqueness,
then require local balance and alternating changed bonds in this panel.
Retain the counts of literal changes. Test IDCode creation on the
coordinate-generating path as documented by IDCodeParser. Compare
the same graph fields in both modes. Reuse the restricted text reader
for the earlier cross-toolkit protocol.

Evaluate raw ring enumeration separately from minimum size and
membership. On the fixed development projection measure the rank
of all listed cycles before any distance filter. Use shortest paths
on the graph with one edge removed for minimum sizes. Attribute
guard-only enumeration results separately, even where minimum
sizes are available on the unmodified library.

Treat small-ring flags as a separate contract from membership in
any ring. A correct minimum size of three independently establishes
membership in a ring of at most seven atoms. Preserve enumeration
limits and use known minimum sizes in the proposed flag correction.

## 2026-12-31 · Priority changes and transport integrity

Compare mapped local configurations separately from CIP descriptors.
A remote carbonyl changes priority without requiring a local inversion.
For a pseudoasymmetric spiro junction compare both orderings of the
two arms, then break the tie by isotope and remove the label on the
same molecule. Preserve the sign of the geometry separately from
the case of a descriptor.

Check binary exports before decoding them into pixels. Use independent
encoders and verify the final PNG chunk, including its checksum.
A viewer can accept an incomplete stream. Group mmp-015 with the
unapproved JSON output corrections. Retain the earlier link and the
three separately executable examples.

A reflective test call alone did not satisfy the public method map.
Exercise the public Base64 decoder on aligned data as well. Record
incidental calls during initialization separately when diagnosing
method windows.

## 2026-12-31 · Missing fit and reaction output fields

For a centered three-point slope, mark fewer than three available
rows as unavailable. Keep the public calculator check outside routine
JUnit because of its large work arrays. Check the partial summary and
the first complete fit in the normal suite. Retain the existing
one-size generator observation separately.

Pool the three changes to successful classification results. The
registry corruption is S3-A because different database identities can
produce the same stored identifier. The molecule reference and label
issues are S1-A. Preserve mode-specific yield packing. Run repeated
calls in a temporary directory and compare complete classification
results. Include the previously untested electrocyclic and Cope paths.

Count the anchored meso examples under canonical-010. Inverting one
group changes the pin's representative but preserves the decoded set.
Reuse the generated dispatch case when two mutations call the same
test. Each source edit must still compile independently and be caught
at the specified assertion with a fresh baseline and mutant JVM.

## 2026-12-31 · Labelled site symmetry and timing

Use rooted words and permutation counts for the [tree study](labelled-trees.md).
Include symmetry-equivalent placements so a cache that depends on edit
history can be detected. Check the two terminal charge states per
element separately. Keep the larger sizes local to limit CI time.

Version the [benchmark plan](domain-benchmarks.md) for the new repeated
edit workload. Require independent orbit counts during setup and a
fresh-build comparison during timing. Keep noisy throughput measurements
out of acceptance criteria. Exercise late arrivals in the fragment
worker with a scripted queue to avoid relying on scheduler timing.

## 2026-12-31 · Crossed corrections and polar probes

For [mapped methyl sites](ccd-methyl.md) cross the two isolated changes
with the original pin and the jointly repaired build. A decoding failure
prevents the priority check on that path. Count it once. Verify the
source before and after writing and preserve raw observations.

Keep the [polar image](polar-image.md) suite with the other ray-casting
tests in the challenge runner. The initial full-trace JVM exceeded
120 seconds while repeatedly constructing caught bounds exceptions in
getBuriedness. Retain the usual JVM fast-throw optimization for this
group and the existing timeout and assertions. Keep [cell drawing](cell-depiction.md)
comparisons local to a JVM to avoid dependence on cross-platform fonts.

Use [three successive coverage forks](run-evidence.md#coverage-jvms)
for ordinary classes after the hosted coverage timeout. Keep a fourth
fork for exact exception frames. Preserve the per-fork timeout and
verify the full method inventory after joining the reports. Rerun
both sorts of the individual method panel separately.

## 2026-12-31 · Measured inputs and crystal contacts

Compare the original per-role inputs and class counters to the
[release packet](release-inputs.md) even when the totals match. Keep
synthetic trust and hypothetical review separate from live decisions.

Use [3PTB](crystal-pose.md) as a development example for paired file
formats, [contacts](crystal-contacts.md) and [assembly](pdb-residue-stereo.md).
Keep the source records local. Publish only the
source hashes and summaries. Distinguish author insertion codes. Use both
native reader frames when evaluating neighbours. Keep the relative
stereo correction separate from the overflow proposal because it
also changes the identity of isolated residues on the pin. Record
a merge dependency even though the patches merge cleanly.

Count the new [MMFF assignment](mmff-plane-atlas.md) as another
comparison for mmffparam-001. Check lock masks in both storage orders
and retain the [rollback cases](constrained-pose.md) in the total.

## 2026-12-31 · External drawings and terminal isotope symmetry

Use the first [PubChem shard](pubchem.md) for exploration. Retain every
development record and all eight graph differences. Separate redundant
atom parity, drawn wedge direction, bond order and radical annotations.
The initial radical comparison missed singlets specified through
carbon valence. Check that convention with a separate removal.

The first drawing prediction depended on raw distances. Keep the
325 differences and report the angle-based check separately. Freeze
both before a broader trial. The automated check_ccd reviewer on
2026-12-31 independently normalized lengths and computed triangle
orientations. It reproduced every defined angular sign, identified
the redundant atom field as a second comparison and flagged the
radical coverage gap. The [report](../reports/pubchem.json) records
the split, site selection, prediction and observation digests. This
review provides no release authorization or physical assignment for
ambiguous sites.

Use orbit counts and traversal permutations for [alditols](alditols.md).
Request new helpers after isotope removal. This protects the case
where the formerly distinguishable ends become interchangeable.

## December 31 · Matrix defaults and internal implementations

Use a test-only package helper for the operator returned internally
by Matrix.svd. Exercise the public Matrix interface on both a factory
object and a minimal view. Attribute a default body only when execution
enters it. Resolve each mutated owner without initialization through
the witness class loader and compare its real origin path before
invoking its test. This permits package-private owners without making
any production class public. Keep the factory's exact pure Java
diagnostic in the expected mutation transcript for ATA alone.

## December 31 · Patent stereo and exact docking ties

Count each written correspondence as a file-level expectation. Assign
local signs from the lexical order before running Java. Retain changes
of handedness on export only after correcting for the observed index
permutation. Check double-bond relations with and without simultaneous
slash reversal. Bind the two panels separately. Preserve overlaps and
avoid claiming either chemistry validation of patent text or separation
of reactant families. The automated grantreview check independently
reproduced the sampled signs and identified the participant overlap.
It also prompted the exception-recording correction and explicit count
checks. It cannot sign the release.

Keep tie experiments outside the deterministic Java contract. Test
every subset for the nine-start fixture. Use exact floating-point
equality for admission at the cutoff. Separate the order-preserving
diagnostic from the unchanged implementation.

## December 31 · Zero-mass component selection

Treat the uniform grid as half-open. An exact zero cannot belong to
an empty leading interval. Preserve the pinned failure separately
from the proposed correction. Verify the observed seed independently
by modular integer arithmetic and keep the nearby ticks as controls.
Do not change weight validation or the fallback for an incomplete sum.
The sampler change shares Mixture.java with the pending distribution
proposal, so the pool was revised before review. Preserve the upper
endpoint compatibility note. The pooled rating stays S2-A.

## December 31 · Dynamic closest pairs

Test every reported pair against a fresh scan of active points.
Permit ties, preserve ascending endpoints and check the returned
distance independently. Pool both cache errors. Keep this internal
helper separate from the public centroid merge proposal because its
two affected methods have no identified production caller. Include
the single-edge increase after a whole-point refresh in the regression.

## December 31 · Sequence and structural evidence

Use sequence labels before atom serials to resolve equal chain and
author numbers. Preserve the order for distinct numbers in this
proposal. Check chain boundaries and record the overlap with historical
cysteine failures. The PDB example is a development fixture.

Count the union of the two patent cohorts by source record. Require a
labelled bijection before attributing any bond shifts to aromaticity.
Use equal graph sizes even when the secondary matcher runs alone.
Check explicit hydrogens from bonds and tokens without inferring the
answer from a Java valence helper. Retain the sparse PubChem interval
and initialize its empty selection at zero. The held-out partitions
are still reserved. Check radial regression with dyadic kernel values
so that the single-precision training cache can store them exactly.

### Verify the observation tools alongside the Java tests (2026-12-31)

Include the dependency-free bridge, ring, tie, pose, child session,
leaf, method window, receiver and unmapped audit checks in
`project.py verify`. These 13 scripts exercise 43 unit tests plus the
exhaustive six-vertex cycle check. The receiver fixture uses the
already prepared JUnit classpath. Keep the receipt replay after all
four verification stages in CI, since it requires complete receipts.
Keep NumPy and Gemmi checks in the documented comparison environments.

## December 31 · Ring reflection and pose assignment

Separate individual pseudo flags, molecular handedness and reversible
identity. A superimposable mirror follows from a labelled graph mapping
that respects the local orders. Test this before allowing a whole ring
to be inverted. Count repeat failures from one mechanism as one review
item. Protect already stable absolute IDs in the candidate comparison.

Measure redocking in the receptor frame twice using different assignment
algorithms. Retain the stricter nitrogen roles alongside the resonance
comparison. Report search conditions and repetitions separately. The
native-defined site and retained calcium limit interpretation.

## December 31 · Separate pair equations from atom assignment

Use all parameter combinations in a disposable JVM for the isolated
MMFF test, then require independent atom assignments and pair membership
on explicit development structures. Keep signed summation errors scaled
by absolute contributions. Preserve the graph of every incomplete
record. Restrict geometry checks to structures with complete coordinates.
The [study](vdw-grid.md) records the preselected bounds and failure
controls. Keep the external comparison environment separate from
routine Java verification.

## December 31 · Torsion grids and original outputs

Keep documented torsion histogram centers distinct from subsequent
spline abscissae. Test generated inverses against a reflected resource
row. A separately stored mirror distribution is an empirical input
with its own support. A failed comparison between such distributions
requires scientific interpretation before a patch can be justified.

Include the originally captured role output digests in the release
rehearsal, separately from inputs and review authority. Preserve the
semantic controls even when an archive has been consistently updated.
No fixture supplies a production trust anchor.

Keep the counterfactual resource study in inverse_capture.py separate
from natural_inverse_capture.py. Give the natural study its own raw
files and lock. Recompute under the new binding and check the earlier
prefix independently. The older capture in the separate study checkout
remains untouched.

## December 31 · Minimized coordinates

Measure frozen positions, recomputed endpoint energy and minimizer
status separately. Preserve order-dependent differences even when
each final geometry is locally stable. Use independent continuation
and symmetric probe displacements for diagnosis only. Neither changes
the returned reference coordinates or the threshold for comparison.

## December 31 · Validate the whole identity partition

Test equivalent as well as distinct presentations. A smaller count
of split classes can hide collisions between previously separate
identities. Inspect mapped parity and absolute group membership
after decoding, even when the encoded bytes are stable. Keep this
regression in the existing stereo draft and block its previous SHA.

## December 31 · Ring labels and reaction identity

Assign a ring neighbour its lexical digit position at both ends.
Use a separate cohort when either end of a mapped comparison needs
that rule. For the joint reaction study merge only identical source
rows with equal map and composition metadata and disjoint sites.
Keep temporary neighbour labels outside the source molecules.

## December 31 · Fitting contracts

Use public calls and inspect private outputs only where the Java
port stores results without getters. No new getter is required by
the parity target. For a masked solver check the parameter order
in the returned covariance separately from the fitted coefficients.
Keep the internal matrix tests separate from public coverage.

### December 31 · Direct method entry markers

Use per-test atomic flags for the temporary entry probe after
checking both the targeted and incidental hits against the
[previous recorder](method-panel.md#checking-the-direct-entry-recorder).
Keep entry evidence separate from coverage and scientific assertions.

## December 31 · Separate whole-pose and local coordination errors

Define the native copy by archive links. Include alternate ligand
copies as wrong-site controls. Validate the coordinating distance
along with the whole-ligand RMSD and record zinc charge and links
after extraction. Keep repeated searches out of the denominator.

## December 31 · Distinguish atom ordering from protonation choices

Use atom permutations to check charge and aromaticity independently
of pH. Compare paired neutral and deprotonated inputs for the same
scaffold. Treat specific metal-bound tautomers as alternative inputs.
Keep the docking correction separate from merged PR 228, which
balances an outstanding total charge in a different caller.

## December 31 · Bounded scale checks and invocation evidence

Use the negative translation as a safe regression for index narrowing.
Keep resource exhaustion checks outside JUnit in a process with a
heap and wall time limit. For the call diagnostic retain the
invoked declaration, actual receiver and predicted override separately.
A normal return does not certify the declaration body or its semantics.

## December 31 · Compare alkene geometry by mapped references

Use a fixed external map pair for local geometry across changes
of atom numbering. Keep both raw and transformed observations.
On the synthetic halogen panel check CIP labels separately.
Do not read a change in raw bond parity as chemical inversion.

## December 31 · Bound reaction fixtures

Use explicit external maps to state independent geometry expectations
for portable reaction cases. Recheck the serialized candidate
against those expectations even if the recorded checksum matches.
Keep this probe outside instrumented coverage and the public pilot
interface. Independent review is pending.

## December 31 · Distinguish pose recovery from exact replay

A joint correction can move a ligand to a different optimum even
when each individual regression test passes. Compare contacts and
whole-ligand poses separately. Preserve exact replay failures when
adding factors identified after an initial comparison. Keep this
single-site sensitivity experiment separate from any powered claim.

## December 31 · Single-mark controls in conjugated chains

Changing a direction can affect both neighboring double bonds.
Test the predicted two reversals and retain unchanged sites in
both roles as negative controls. Exclude edits that introduce a
conflicting second mark on the same end.

## December 31 · Repeated axial components

Use counts of orientation per component type to challenge relative
identity. Keep arbitrary group numbering and atom ordering separate
from the independent group-inversion equivalence. Record the extra
challenge under canonical-007. Preserve the submitted revision and
test its dependent follow-up as a separate head including the parent.
Run overlap checks both ways, once per version of the stack.

## December 31 · Regenerate the full coverage report

Keep the execution data in the hosted bundle and the coverage
receipt. Regenerate XML with the pinned CLI and bytecode in a fresh
folder. Verify it before extracting method or class evidence. This
comparison is within a run. Session IDs and timing can differ
across separate runs. The receipt is still an integrity check and
cannot establish independent origin.

## December 31 · Check the reviewed behavior inventory independently

Retain component classifications and behavior names per signature
from the separate inventory review. A grouped operation can disappear
without changing the execution call map. Compare this record when
rehearsing a release even if every submitted digest agrees.

## December 31 · Numeric array precision

Require integer equality and inspect packed codes separately from Java
round trips. Include one grid interval and four endpoint ulps in the
floating point bound. For adjacent doubles at 64 bits, a representable
midpoint can coincide with an endpoint. Require exact recovery in that
case. Keep corrected encoding separate from accepted Java observations.

## December 31 · Natural inverse path evidence

Preserve the original nearest-center comparison and all exhaustion
slots. Check individual geometry separately with RDKit. Exact peak
agreement is a diagnostic for this discrete sample and does not
extend to minimized coordinates. Keep both reports as development
evidence pending scientific review.

## December 31 · Verify coupled ring exchanges

Check equivalence of complete permutations at a spiro junction.
Exchanging both pairs is even. Do not infer independent exchange
of each tied pair from local ranks. Verify graph parity with original
tags in Standard InChI and integer geometry. Record both directions
of IDCode compatibility before considering any correction.

## December 31 · Static force-field comparisons

Apply the same bounds to the static field on exactly the original
development records. Compare explicit static torsion and plane terms
with the standard coefficients as a negative control. Preserve the
default field driver path and keep the additional variant explicit.

## December 31 · Retain acceptance rules before measurement

Keep the original measurement, benchmark and sampling plans outside
the packet under review. Verify their combined digest independently
of report receipts. A new review can change the decision about a
result but cannot establish the rules used before it was collected.

## December 31 · Utility contracts

Keep the unsigned, zero-padded byte comparison separate from the
signed lexicographic comparators. Preserve each API's prefix rules.
Review each utility change separately because the four fixes share
neither call paths nor preconditions. Treat the empty reader expectation
as an inference from the ordinary missing-field path.

## December 31 · Four explicit ligands

Use graph colours without atom maps to establish constitutional
distinction. Resolve ring neighbours at the local digit. The virtual
hydrogen correction for an initial methine is inapplicable to a carbon
with four explicit neighbours. Keep whole-record sanitation failures
even when every target fragment passes in isolation.

## December 31 · Product selection and fragment exposure

Preserve the original composition partition. Report a separate
overlap indicator for each reserved family observed in development
reactants or agents. Count shared source rows once and retain the
panel memberships. A product-only split leaves these roles unrestricted.

## December 31 · Single bonds in anhydride classification

Apply the bond order in the group definition explicitly. Check a
ring closure independently from a walk returning along the same
bond. Retain both initial interpretations as negative controls.
Keep C=O and C=N in one change to the shared predicate. The count
width and scoring changes in functional-group-001 can be reviewed
separately because their compatibility decisions differ.

## December 31 · Keep local and instrumented class partitions identical

The ordinary test fork exceeded 120 seconds during local validation
of the carbonyl panel. Use the existing coverage partition for both
runs. Retain all test classes, the separate exception trace group,
the per-process timeout and the cumulative report checks. This changes
the amount of work in each process and may change which tests share
JVM state. Compare the complete test inventories and outcomes.

## December 31 · Test relative configuration in a common atom order

Translate rank parity to atom indices before a geometric comparison.
Use one inversion bit per declared pseudo group and require agreement
across its members. A one-centre error must still fail. Keep the
OCL bridge-length table separate from the geometric evidence.

## December 31 · Bond orders and explicit valence

Use exhaustive leaf elimination on neutral closed-shell trees as
a separate expectation. Keep missing coordinates visible. Distinguish
a heuristic disagreement from an identified counting error. Pool both
BondOrderCalculator proposals and retain their separate controls.
Reject the first length fallback because it changed 49 longer-bond
cases. Restrict the new estimate to terminal halogens adjacent to
a carbon pair with independent length support for a triple bond.

## December 31 · Distinct anchors and stereo tie dependency

Compare represented sets and class partitions separately. Total ID
counts can conceal simultaneous joins and splits. Retain the approved
revision of PR 357. Keep the anchor follow-up out of standalone use
and require the exact predecessor before approval and submission.
The complete Java gate remains closed.

## December 31 · Retry only a stalled ranking

Keep the normal ranking path unchanged until it cannot split the
remaining ranks. An early provisional orientation changes previously
stable keys. Count key changes separately from comparisons whose
failure flags were cleared. Require the exact parent and check both
stages of both stereo stacks before publication.

## December 31 · Measuring changes in validation evidence

Keep [incremental counts](validation-progress.md) separate from
scientific acceptance. Compare two committed snapshots on compatible
inputs. Report net changes and current gaps by domain. Do not use an
average of unrelated coverage percentages as a release estimate.

## December 31 · SVM constructor and stored settings

Check metadata separately from training effects. Retain the regression
type restriction and validate the stored value against the explicit
setter. Preserve the automatic tuning and solver defaults. A public
constructor that always throws is reproducible. The intended role of
the argument remains unclear, limiting confidence in the proposed fix.

## December 31 · Paired population evidence

Require the specified ordered seed sequences and independently
classify conformer geometry. Check the two captures against the
stored aggregate, including raw digests. Seed labels alone do not
prove that holdout coordinates were generated independently. Retain
the original observations and the [read-only replay](population-replay.md).

## December 31 · Map queries and centre weights

Check the position on each axis independently. A one-node axis
has no neighbour for interpolation and a single node has zero
distance to itself. Pair the centre weight correction with the
earlier neighbourhood bounds fix because a finite weight alone
does not guarantee that all 16 updates are applied.

## December 31 · Relative stereo transformations

Group labels are arbitrary. Test label exchange independently of
permuting the atoms and of inverting all centres of one group. Check
the latter by enumeration of the configurations allowed by each drawing.
An identical expansion alone cannot establish that different group
partitions must have identical encodings. Report that diagnostic
separately. Keep the cases with reflected arms in a separate stratum,
including all mismatches. Require the [same parent](group-order.md)
and check both the individual and combined changes before review.

## January 1 · Line-search side effects

Use an analytic objective and the best evaluated point to test the
reversal. Check the first accepted step as well as the final answer.
A better result on one objective can move an unrelated docking pose
in either direction. Keep both failing trajectory comparisons visible
in the [combined trial](line-recovery.md) while checking the delivered
coordinates and scores independently. No exception has been approved.

## December 31 · Package access in tests

Resolve test calls through methods declared in the analyzed sources,
regardless of package. Apply the public-member filter to calls into
the upstream binary, preserve the declaring type's visibility and
measure actual entry separately. This corrects attribution for
[GramAccess](gram-operator.md) and the line-search bridge.

## January 1 · Periodic profiles and internal access

Use a half-open turn for maxima and a continuous local interval for
the limits of each peak. Check the stored weights and angular ranges
independently from the integer strain classifications. Preserve the
choice of the normalized entry when both orientations are available.
Keep the four related [TorsionDB changes](torsion-cycle.md) together
for review. Access package-private types only from test code. Verify
the helper's behavior against a separate chemical or mathematical
construction before counting any additional measured reach.

## January 1 · Return slots and aligned paths

For four rotors, keep exhaustion in the denominator and assess terminal
distances separately from sector labels. Use the paired schedule
for exploratory path comparisons. Keep the simultaneous bounds
limited to the [original family](four-rotor-protocol.md). Preserve
paired observations across repetitions and check both raw captures.
Record direct tests of inactive [ordering and copy helpers](internal-orders.md)
separately from the public operations that might use them.

## January 1 · Tied carbon ligands

[Third-sphere checks](third-shell.md) restrict expansion to unshared
single-bond paths on tied arms. Keep the original two-sphere selector
unchanged so its development population can still be replayed. Count
unlabelled comparisons separately and retain both geometric readings.

## January 1 · Docking comparisons

Retain both build contexts for the [line-search effect](line-docking.md).
Keep the first and closest returned poses separate. The 2 Å cutoff
cannot replace per-pose distances or demonstrate search equivalence.
For shape overlap, evaluate both the published cutoff and the full
integral on the same two poses. Use the latter for explanation only.

## January 1 · Vetoes and assignment counts

Keep the first pass intact for already maximal ion assignments.
Check [maximum cardinality](ion-paths.md) independently of the choice
between equivalent ions. Keep the separate [bonded permutation](center-assignments.md)
tests and record costs for artificial large classes. For [tautomer
sequences](tautomer-sequence.md) separate representational order from
the count of chemically distinct structures.
