# Java Reference Validation 1.0 · 2027-01-01

**Rust CLOSED.** The [dashboard](dashboard.md) records partial evidence across
the domain matrix. Review the [897 pinned findings](upstream-review.md),
[decision history](decisions.md), [gate](../validation/gate.json) and
[Bootstrap handoff](bootstrap-handoff.md). No upstream pin or accepted
reference has changed.

Two attempts at ordinary verification exceeded the 120 second fork
limit on the carbonyl panel. Both logs were retained locally. The
repeat uses the same class batches as instrumented verification.

## January 1 hosted replay of 192a5e6

Both [hosted jobs](https://github.com/ManuelSe/ocl-rs/actions/runs/53062012518)
passed. All 3,417 tests replayed. Reach and mutations matched.
The local run waited for an unfinished worker at
ExhaustiveFragmentsStatistics lines 174–176. The hosted run had
two fewer covered lines and one fewer branch in models. The other
116,735 records agreed.

## January 1 hosted replay of c4ce9da

Both [hosted jobs](https://github.com/ManuelSe/ocl-rs/actions/runs/53059462754)
passed. All 3,415 tests replayed. Reach and mutation reports agreed.
Of 116,738 line and branch records, three differed. The hosted run
waited for an unfinished worker at ExhaustiveFragmentsStatistics
lines 174–176. This accounts for the entire scope difference of two
additional lines and one branch in models.

## January 1 hosted replay of 9405353

Both [hosted jobs](https://github.com/ManuelSe/ocl-rs/actions/runs/53056908755)
passed. All 3,410 tests replayed from the downloaded evidence. Coverage,
scope and mutation results matched locally, including all 116,738
line and branch records.

## January 1 hosted replay of 3c6bfb7

Both [hosted jobs](https://github.com/ManuelSe/ocl-rs/actions/runs/53054882867)
passed. All 3,392 tests replayed from the downloaded evidence. Coverage,
scope and mutation results matched locally, including all 116,738
line and branch records.

## January 1 hosted replay of eb90756

Both [hosted jobs](https://github.com/ManuelSe/ocl-rs/actions/runs/53052894578)
passed. All 3,387 tests replayed. Method reach and mutation reports
matched. Three of 116,738 line and branch records differed, changing
the group totals. The hosted worker was still busy at one poll in
ExhaustiveFragmentsStatistics lines 174–176. The local run did not
take the extra wait.

## January 1 hosted replay of 578d196

Both [hosted jobs](https://github.com/ManuelSe/ocl-rs/actions/runs/53050710768)
passed. All 3,383 tests replayed from the downloaded evidence. Coverage,
scope and mutation results matched locally, including all 116,738
line and branch records.

## December 31 hosted replay of 42bb791

Both [hosted jobs](https://github.com/ManuelSe/ocl-rs/actions/runs/53048519495)
passed. All 3,373 tests replayed from the downloaded evidence. Coverage,
scope and mutation results matched locally, including all 116,738
line and branch records.

## December 31 hosted replay of d8baccc

Both [hosted jobs](https://github.com/ManuelSe/ocl-rs/actions/runs/53046017326)
passed. All 3,363 tests replayed from the downloaded evidence. Coverage,
scope and mutation results matched locally, including all 116,738
line and branch records.

## December 31 hosted replay of 598bf2f

Both [hosted jobs](https://github.com/ManuelSe/ocl-rs/actions/runs/53043082569)
passed. All 3,359 tests replayed from the downloaded evidence. Coverage,
scope and mutation results matched locally, including all 116,738
line and branch records.

## December 31 hosted replay of 06d317d

Both [hosted jobs](https://github.com/ManuelSe/ocl-rs/actions/runs/53039867901)
passed. All 3,355 tests replayed from the downloaded evidence. Coverage,
scope and mutation results matched locally, including all 116,738
line and branch records.

## December 31 hosted replay of 0107844

Both [hosted jobs](https://github.com/ManuelSe/ocl-rs/actions/runs/53036811674)
passed. All 3,347 tests replayed from the downloaded evidence. Coverage,
scope and mutation results matched locally, including all 116,738
line and branch records.

## December 31 hosted replay of 28c4925

Both [hosted jobs](https://github.com/ManuelSe/ocl-rs/actions/runs/53032316800)
passed. All 3,340 tests replayed from the downloaded evidence. Public
reach and mutation results matched locally. Three of 116,738 line and
branch records differed. The hosted run took the unfinished-worker
branch at ExhaustiveFragmentsStatistics lines 174–176. This also
changed the group coverage summary.

## December 31 hosted replay of ce26d82

Both [hosted jobs](https://github.com/ManuelSe/ocl-rs/actions/runs/53028141104)
passed. All 3,328 tests replayed from the downloaded evidence. Public
reach and mutation results matched locally. Three of 116,738 line and
branch records differed. The hosted run took the unfinished-worker
branch at ExhaustiveFragmentsStatistics lines 174–176. This also
changed the group coverage summary.

## December 31 approved submissions

The watcher recorded [PR 358](https://github.com/Actelion/openchemlib/pull/358)
for all three Sketch corrections and [PR 359](https://github.com/Actelion/openchemlib/pull/359)
for both JChemistryView corrections. Both PRs were open at registration.
The same checks confirmed [PR 360](https://github.com/Actelion/openchemlib/pull/360)
for dense histograms and [PR 361](https://github.com/Actelion/openchemlib/pull/361)
for PheSA atom order.
[PR 362](https://github.com/Actelion/openchemlib/pull/362) was opened
for retaining product fragments from one reactant.
Both ODE corrections were submitted in [PR 363](https://github.com/Actelion/openchemlib/pull/363).
[PR 364](https://github.com/Actelion/openchemlib/pull/364) covers the
nitro oxygen charge correction.

The watcher records [352](https://github.com/Actelion/openchemlib/pull/352)
for spiro junctions, [353](https://github.com/Actelion/openchemlib/pull/353)
for ring handedness, [354](https://github.com/Actelion/openchemlib/pull/354)
for peptide order, [355](https://github.com/Actelion/openchemlib/pull/355)
for residue stereo, [356](https://github.com/Actelion/openchemlib/pull/356)
for reaction classification and [PR 357](https://github.com/Actelion/openchemlib/pull/357)
for stereo ranking and repeated arms. All six were open at registration.
The reviewed branch for 357 carried a descriptive suffix. Its exact
commit, branch and both diff views were verified before the queue
retried the original approval. Four altered proposals were rejected. The reference
pin and scientific dispositions are unchanged.

## December 31 hosted replay of 6d8471e

Both [GitHub jobs](https://github.com/ManuelSe/ocl-rs/actions/runs/53024628762)
passed. Rebuilding coverage from the downloaded execution probes
reproduced the archived XML. All 3,324 tests replayed. Method reach,
mutations, scope and all 116,738 line and branch records matched locally.

## December 31 hosted replay of d2c6c46

Both [GitHub jobs](https://github.com/ManuelSe/ocl-rs/actions/runs/53021041865)
passed. All 3,324 tests replayed. Method reach, mutations, scope
and all 116,738 line and branch records matched locally.

## December 31 hosted replay of e8894aa

Both [GitHub jobs](https://github.com/ManuelSe/ocl-rs/actions/runs/53018247537)
passed. All 3,323 tests replayed. Method reach, mutations, scope
and all 116,738 line and branch records agreed with the local run.

## December 31 hosted replay of ae19130

Both [jobs](https://github.com/ManuelSe/ocl-rs/actions/runs/53015084629)
passed and all 3,323 tests replayed. Reach and mutations matched.
Only three of 116,738 line and branch records differed. The hosted
run saw an unfinished worker on lines 174–176 of
ExhaustiveFragmentsStatistics. This changed group coverage.

## December 31 hosted replay of 8b840dd

Both [jobs](https://github.com/ManuelSe/ocl-rs/actions/runs/53000192731)
passed and all 3,322 tests replayed. Public reach and mutations matched.
Seven of 116,738 counter records differed. The hosted run entered the
busy-pool fallback in MulticoreExecutor at lines 101 and 108–110.
The local run also saw an unfinished worker during polling at
ExhaustiveFragmentsStatistics lines 174–176. These scheduling paths
changed group coverage. No identical scope or sign-off is claimed.

## December 31 hosted replay of be0a898

Both [hosted checks](https://github.com/ManuelSe/ocl-rs/actions/runs/52997056284)
passed. All 3,320 tests replayed. Method reach, mutations and all
116,738 line and branch counter records matched locally.

## December 31 hosted replay of 1ba2ee0

Both [hosted checks](https://github.com/ManuelSe/ocl-rs/actions/runs/52992811718)
passed. The downloaded bundle replayed 3,318 tests. All 116,738
line and branch counter records matched, as did method reach and mutations.

## December 31 hosted replay of 2fb480e

Both [hosted checks](https://github.com/ManuelSe/ocl-rs/actions/runs/52989411748)
passed. The downloaded evidence replayed all 3,317 tests. Reach, mutations
and all 116,738 line and branch counter records matched locally.

## December 31 hosted replay of b2215d0

Both [hosted checks](https://github.com/ManuelSe/ocl-rs/actions/runs/52975234652)
passed. The downloaded evidence replayed all 3,306 tests.
Method reach and the mutation report agreed. The only differences in
line and branch coverage were in the worker completion loop at
ExhaustiveFragmentsStatistics lines 174–176. The hosted run waited
for another poll. The local run found all workers finished.

## December 31 hosted replay of afab5c8

Both [hosted jobs](https://github.com/ManuelSe/ocl-rs/actions/runs/52979042611)
passed. All 3,309 tests replayed from the downloaded evidence. Method
reach and the mutation report agreed. The worker completion loop in
ExhaustiveFragmentsStatistics lines 174–176 accounts for all changed
line and branch counters. This time the extra poll occurred locally.

The first uninstrumented run with BridgeheadTest timed out in the
Maven fork during concurrent docking and conformer captures. Repeating
on separate CPU cores passed verification and coverage with the same
120 second timeout, 3,310 tests and 177 mutation checks. Use separate
cores for long captures when running the ordinary verification suite.

## December 31 hosted replay of f9d4822

Both [hosted checks](https://github.com/ManuelSe/ocl-rs/actions/runs/52984774477)
passed. The downloaded artifact replayed 3,310 tests. Reach, scope
and domain mutations matched. All 116,738 package-qualified source
lines had identical covered and missed instruction and branch counts.

## December 31 scope completeness rehearsal

[Release inputs](release-inputs.md#classification-and-behavior-inventory)
now cover missing aliases, changed classifications and dropped
behavior requirements. All 49 synthetic tests passed, including
5,619 damaged field variants. Independent production review is pending.

## December 31 release protocol rehearsal

All 51 synthetic checks passed with 5,622 damaged field variants.
Eight changes to planned acceptance rules failed against an
independent protocol digest. Production still lacks an independent
record and approval. See [release inputs](release-inputs.md).

## December 31 coverage replay

[The replay](release-checks.md#replaying-a-downloaded-java-run)
now includes raw JaCoCo execution data. One changed line count
survived the previous summary check. It failed direct XML regeneration.
Check older hosted bundles at their own revisions. Do not infer raw
probe coverage from an archived XML file alone.

## December 31 disconnected biaryl axes

[Axis counts](axis-counts.md) extend the known canonical-007
limitation. The separate follow-up to upstream #313 removed 47
remaining class splits in the main 1,800 drawings. The other 1,152
two-group controls retain 44 split classes. The approved #313 was
preserved. The local review interface holds canonical-011 pending
the exact parent. No new scientific exception is counted.

## December 31 local changes in conjugated chains

[The shared-direction study](conjugated.md) checked 328 original
and perturbed strings. RDKit agreed on 4,784 local relations. Each
Java build passed 23,920 comparisons. Clearing a direction before
the next double bond was reached failed the synthetic triene panel.

## December 31 zinc contact sensitivity

[The linked-site study](zinc-factors.md) separated contact recovery
from whole-ligand RMSD. Across 32 subsets the top poses recovered
the Zn–N1 distance in 20 cases without perturbations and all 32
after twelve. Two longer runs differed from the earlier integration
captures. Accounting for exponential-map and ShapeVolume changes
reproduced every byte. The original failures remain visible. No
docking default or independent expectation was changed.

## December 31 portable geometry checks

[Mapped reaction traces](alkene-traces.md) exercise 14 double
bonds through five operations and two traversals of the direction
marks. Reference candidates include the raw ordered observations
and the bound inputs. Two fresh captures agreed and the replay
controls caught a rehashed parity change. Chemical expectations
are separately authored. No provisional baseline was replaced.

## December 31 substituted double bonds

[Grant records](branched-grants.md) added 889 local sites per side.
The independent RDKit and Java readings agreed with the lexical
expectations. Ten raw changes on the combined tree were exactly
accounted for by index order. The 256 synthetic cases also catch
the inverted branch comparison mutant.

## December 31 MMFF94s

[MMFF94s+](plus-fields.md) exercised all eleven additional torsion changes.
The four scale differences reproduce force-003. The direct prediction
and the subsequent independent calculation remain separate.

[Whole static fields](ccd-static.md) now cover both insertion orders
and cutoffs. All combined Java results matched. Known pin and master
failures and 20 D22 components in the RDKit comparison are retained.

## December 31 default cage templates

[Three additional tests](inventor-cages.md) check the cycle structure
of the template cores, rescaling, reflection, independence between
instances and local indexing. All passed with assertions on and off
against the pin, PR parent and integrated tree. A scale mutation
targets the coordinate comparison.

## December 31 population replay

The new [independent reader](population-replay.md) checked all six
original captures and a fresh generation. All 12 tests passed, including
the holdout substitution control. Four synthetic tests run in ordinary
verification. The full replay runs after population-java and leaves
the checked-in aggregate unchanged.

## January 1 reaction centers and tautomer sequences

[Ion assignments](ion-paths.md) expose mapper-007. The correction
was pooled in mapper-group-002 at b727b5369, S2-A. The review app
shows three Java examples. All were run separately on the original,
pooled and integrated trees. The repaired search found 23,767 more
pairs across 23,281 constructed inputs. Remapping can be expensive
with many vetoes. See the [warmed measurements](ion-benchmark.md). Both prior trajectory discrepancies remain open.

The [bonded path](center-assignments.md) and [tautomer order](tautomer-sequence.md)
have separate controls. Ignoring a veto and reversing the bond-order
comparison each fail the designated assertion.

## January 1 line-search impact on 3PTB

Both [docking comparisons](line-docking.md) reproduced all 32
settings in four fresh processes per build. All top poses remained
within 2 Å even with strict assignments. The isolated correction
moved 18 top poses farther from the crystal and 11 closer under the
resonance-aware comparison. The review draft now reports the changes.
For the [stretched shape](pose-accuracy.md), two more cross pairs
fall within 3.2 Å. Without the cutoff the difference drops to 0.00028.
Both portable trajectory discrepancies remain open.

## January 1 third-sphere carbon priorities

The [previously tied sites](third-shell.md) add 4,329 angular assignments.
Each matched before and after IDCode decoding in three builds. The
flattened control lost or reordered 215 priority lists. All five
selector tests and the separate connectivity recount passed locally.
Two Java tests exercise priority ties. The targeted reversal was
detected. A zeroed field survived and remains documented. No change
to the two trajectory failures or the scientific review gate.

## January 1 paired four-rotor runs

The two [four-rotor captures](four-rotors.md) match for all 8,060,928
slots. Every simultaneous interval meets the 0.09 criterion for this
one development compound. The separate path comparison shows different
complete sequences even when first returns match. Collected with
4 and 6 workers. Two independent readers agreed. Twelve synthetic
reader checks include 19 damaged inputs to the Java recount.

[Record checks](internal-orders.md) cover two stereo priorities, a
branch cursor, mapped pairs and incoming components. Disabled production
paths remain disabled. The two earlier trajectory failures remain open.

## January 1 periodic torsions and helper state

[Periodic lookup](torsion-cycle.md) distinguishes a peak merge
from a strain classification and a missing orientation. The three
new corrections are pooled with torsion-006. The 463 heads integrate
without a text conflict. The two known line-search comparisons still
fail. No scientific disposition has been granted.

[Torsion profiles](torsion-profile.md), [mapping state](mapping-node.md)
and [reaction overlaps](overlap-result.md) cover public operations
on nonpublic types using test-only access. The 12 focused checks
passed with both assertion settings across six builds. Mutations
to the ring-closure count and tie comparison failed at the intended
assertions.

## January 1 line search

[Line recovery](line-recovery.md) reproduces the loss of 2,982 better
points on exact quadratics. All 2,982 are recovered in the isolated
and combined corrections. The prior integration build still matches
the portable suite with force-021 outstanding. The 463-head build with
the correction has two residual failures in flexible alignment and
shape optimization. The secondary coordinate and Gaussian checks
pass. The original trajectory checks remain required.

## December 31 relative group order

[Two additional cases](group-order.md) are included in the same
unapproved draft as the fragment and pending-centre cases. PR 357
is still required. For the 61,000 ring drawings outside the axis
subset, the final integration passes all five transformations.
There are still 4,848 failures among 36,664 axis drawings. The reader
returns 2 and retains every failure. Keep these separate from an
independent disposition on the underlying stereochemistry.

## December 31 restored and one-cell maps

[Map checks](som-scoring.md) cover binary and vector references,
input row normalization, restoration, interpolation and a one-cell
training schedule. All three new findings are pooled with the three
earlier training corrections. The capture reader exits 2 for known
differences and zero for the two final builds. The combined 462 heads
integrated without a text conflict.

## December 31 regression settings

[Parameter tests](parameter-coverage.md) include an analytical fit
and inverse transformation of batch predictions. The one-argument
constructor never reaches setNu on the pin. The S1-B proposal is
pooled with the earlier persistence change. It stores the value but
does not implement nu-SVR. All 27 focused corrected checks passed
on the pooled proposal and on the previous integration with the fix.
Earlier characterizations of two separate issues needed the existing
corrected expectations when checking the integrated build.

## December 31 pending stereo configurations

[The ranking correction](pending-groups.md) and anchor correction
share one S3-A draft held for PR 357. All 3,136 newly passing wedge
rows were counted separately from the 2,608 changed IDs. Five reader
controls passed. The report exits 2 for unresolved comparisons.
The earlier eight-leaf limitations and 32 two-group splits remain.

## December 31 progress comparison

Compare two [committed snapshots](validation-progress.md) with
`python3 scripts/validation_progress.py 4b90540`. All 27 consecutive
deltas through 06d317d summed to the same change as the direct
comparison. Six reader tests passed. No scientific sign-off or
acceptance change is inferred.

## December 31 relative groups across components

[Two external groups](outside-groups.md) can receive an ID that
allows twice the expected configurations. The anchor change alone
leaves 512 unstable IDs. The verified combination with PR 357
preserves all 5,632 sets and IDs. The draft is held for that merge.
The independent reader exits 2 with the pin differences retained.
All four reader controls passed. Earlier eight-leaf failures remain.

## December 31 coordinate-based bond orders

[Two bond order changes](tree-orders.md) share one S2-A draft,
pdb-group-022. The omitted halogen reference affected 80 presentations
of five entries. The separate CO check can give a bond order sum
of five in formaldehyde. The tree comparison exits 2 with 62 remaining
differences on eight records. Keep these open as observations.

## December 31 bridgehead nitrogen

[Bridgehead checks](nitrogen-cages.md) reproduced all 120 assigned
nitrogen frames, including 52 relative configurations. Bond type
conversion, rank ordering and relative group normalization resolved
the initial differences. Keep inversion kinetics outside these claims.

## December 31 carbonyl classification

[The carbonyl panel](carbonyl-groups.md) records 738 discrepancies
under one S2-A draft. The correction changes precisely those records
in the 26-leaf comparison. The original graph walk and the original
SMARTS each made a different mistake. Preserve their disagreement
and both corrected analyses.

## December 31 exposure audit

[Role-aware composition overlap](grant-overlap.md) identified 3,449
additional reserved CCD rows and 136,642 additional reserved PubChem
rows sharing a composition with development inputs. Preserve all
records and report by exposure group. No reserved structures were read.

## December 31 four explicit ligands

[All eight stages](grant-four.md) matched at 7,837 sites in both
roles. Four whole reactants failed independent sanitation. A separate
fragment experiment located the valence errors outside the target
fragments. Preserve both results.

## December 31 utility boundaries

[Utility checks](support-boundaries.md) separate a comparator contract
failure from three low-impact cases. Empty input has a weaker contract
than the others. No molecular impact has been demonstrated.

## December 31 equivalent spiro rings

[Two related spiro failures](spiro-pairs.md) are grouped in one S3-A
draft. Standard InChI and exact integer geometry confirm the missing
junction parity and incorrect chirality assignments. Older readers
discard the new parity when writing the affected codes again.

## December 31 natural inverse paths

The [paired study](inverse-results.md) passed every comparison
with a largest absolute gap of 118 in 12,288 seeds. RDKit recovered
the complete path tables from both captures. The inference is
restricted to the three selected keys and four slots.

## December 31 packed numeric arrays

[Packed arrays](number-encoding.md) records three boundary failures in
one S2-A draft. Both decoder directions were exercised. The examples
demonstrate numeric loss at the public API. No real-world PheSA
failure has been established.

## December 31 scale labels and runtime dispatch

[Scale offsets](scale-offset.md) covers loss of negative ticks and
runaway positive ticks in one S2-A draft. Two memory-limited
reproductions were kept out of the ordinary suite. The other
[diagnostic](call-windows.md) distinguishes normal returns to the test
from entry into a particular declaration. No missing method evidence
was promoted to a pass.

## December 31 nitrogen charge during receptor preparation

[The docking-019 draft](docking-nitrogen.md) restores numbering
invariance on imidazolate and preserves charge-separated azides.
All 453 proposals integrated in four orders with 507 overlapping
pairs. The [receptor comparison](histidines.md) tests an explicit
neutral histidine model separately. A lost zinc contact in one
combined condition was absent on the isolated change. Both
comparison runs and the independent check of 1,920 poses replayed.
No default has been changed.

## December 31 zinc coordination and recovery

The [3HS4 study](zinc-poses.md) found 44 of 48 ChemPLP top poses
within 2 Å but none recovered the Zn–N1 distance within 0.5 Å.
All 48 IdoScore top poses met both criteria. Retain both metrics.
The [independent geometry calculation](zinc-shell.md) predicts the
vacancy when three acceptors are present. The real site depends
on the preparation. These are repeated conditions on one structure.

## December 31 weighted fits and fixed coefficients

[The numerical draft](fitting.md) now covers the earlier SVD finding
and two fitting errors. The unit-sigma and leading-mask controls
explain why simpler examples miss both problems. All 963 fits agree
with direct normal equations on af552767d and combined tree dd248b9c.
The 452 proposals integrated in four orders with 507 overlapping pairs.
The draft is local. No change in the pin or scientific defaults.

## December 31 mapped reaction transport

The [ring study](grant-rings.md) adds 22,856 sites. Of the 17,333
grant rows, 5,640 overlap the earlier methine selection. The
[native transport study](grant-transit.md) uses each reaction once.
Two additional index-order ambiguities were resolved by comparing
the local element environments. [Synthetic cages](bridgehead.md)
cover opening two paths at the initial atom. These samples are
development observations with no release review.

## December 31 repeated-arm identity

The regression in b91ead6a5d is addressed in the new local
[canonical-group-010 revision](repeated-arms.md) 46a1935c6.
All 8,704 mapped drawings passed on the isolated fix, pooled
draft and combined tree 098ae4f9. The retired revision remains
blocked. Earlier limitations with enhanced stereo remain open.
The 452 proposals integrated cleanly in four orders. Pair checks
covered 507 overlaps. No upstream change is implied.

## December 31 fixed atoms and convergence

The [constrained relaxation panel](ccd-relax.md) tests 216 independently
solved water geometries. The CCD experiment adds three fixed-atom
masks on 1,797 complete trees in both atom orders. SHU stops near a
saddle on one traversal. Two B3P energy basins persist after further
minimization. These are numerical limitations. Keep the defaults
and the unsuccessful all-fixed status checks in the evidence.

## December 31 torsion histograms and mirror sequences

[The new histogram draft](torsion-bins.md) corrects all 323 reflected
arrays without changing the 7,382 stored ones. All 452 proposals
integrated across 507 overlapping pairs. The combined tree f4223cc2
was checked in four orders. The PR remains local at S2-A.

[Fluoro- and bromobutane](halogen-results.md) passed the graph and
chirality checks. Both captures matched. All 94 statistical failures
involved bromine mirrors with different stored empirical data.
Keep the failures open for scientific review. Do not change the
resources. A [new development study](inverse-protocol.md) tests
naturally generated inverse lookups. Its full captures are pending.

The [release rehearsal](release-inputs.md) now rejects four changed
outputs even when the archive and fixture review have been rebound.
This does not provide an independent reviewer or an approved anchor.

Both jobs for [23baf55](https://github.com/ManuelSe/ocl-rs/actions/runs/52969390010)
passed. The hosted evidence replayed 3,302 tests locally. Method
reach, domain mutations, scope and line counters matched. The next
comparison on f4223cc2 matched all 3,305 portable outcomes.

**Integration warning.** A new stereo probe outside these comparisons
found four pairs of different identities with the same IDCode on
f4223cc2. The same collisions occur on the isolated local proposal
canonical-group-010 at b91ead6a5d. Approval and submission of that
revision were blocked. The parent separates these pairs but gives
38 identities where the symmetry calculation and RDKit both give 36.
Keep this under investigation separately from the torsion results.

## December 31 MMFF94 contributions

The [whole-field comparison](ccd-field.md) reproduced the effects
of force-003, force-004 and force-019. All combined results passed.
RDKit differed on 20 D22 derivative components, which remain visible.
Separate 64-digit Cartesian differences support the analytic result.
The [fresh JVM audit](isolated-windows.md) recovered 110 of 164
selected method pairs in the previous panel. Retain the original
941 ordinary misses separately.

[Four-atom terms](ccd-quartet.md) gave 13,016 gradient mismatches
on the pin for force-004, resolved on master. The filtered torsion
total still disagrees on 1,780 development structures for force-019.
Only the 3,560 affected totals changed with the pending correction
in force-group-007 on master. The local review evidence now records
the study. No approval or change to the proposed patch was made.

The [MMFF94 checks](vdw-grid.md) passed on the pin, 46b34fc3 and
combined tree bf73bb12 with both assertion settings. Decimal finite
differences covered 63,175 pair and distance combinations. RDKit and
independent calculations agreed on the selected CCD trees for
stretching, bends, coupling, electrostatic and van der Waals terms, including all
2,457,378 accumulated derivative components. Keep the five incomplete
coordinate records in the topological and parameter checks only.
The comparison environment is required for the corpus studies.

Both jobs on [9756829](https://github.com/ManuelSe/ocl-rs/actions/runs/52965429672)
passed. The downloaded evidence replayed all 3,300 tests. Coverage
scope, method reach, mutation evidence and line counters matched.
The new local comparison matched all 3,301 portable outcomes on
bf73bb12. All 13 external comparison tests passed, alongside four
grid and three fresh-process checker tests.

## December 31 cyclic configurations and redocking

The [single chlorine study](rooted-rings.md) agrees with the exact
partition, including the coupled relative parities on even rings.
On [uniform rings](uniform-rings.md), the new S3-A proposal preserves
the 7,726 stable IDCodes, fixes 458 inverted round trips and corrects
208 SMILES exports. These counts overlap. No historical records were
rewritten. Keep #309 separate. The 451-head integration tree is
bf73bb12. All 166 earlier outcomes matched within each assertion
mode. Five editor tests still depend on the mode on both combined
trees.

[3PTB redocking](redocking.md) reproduced each of 192 conditions four
times. Both heavy-atom distance calculations agreed over 3,072 poses.
The corrected peptide order changed protonation and sometimes the
ranked geometry. Every first pose was within 2 Å on this development
case. Calcium remained present even with detached waters. Do not use
this complex for held-out claims.

Both jobs on [7ecdc9a](https://github.com/ManuelSe/ocl-rs/actions/runs/52961243382)
passed. All 3,295 tests replayed. Reach, mutation and scope evidence
matched and the line comparison found no differences. The new local
batch matched all 3,299 portable outcomes on bf73bb12.

## December 31 sequence, public structures and radial models

On the [3PTB chain](peptide-order.md), 20 peptide links are missing
on the pin. Twelve follow cysteine and nine involve insertion codes.
Cys220 belongs to both sets. Current master already addresses cysteine.
The new S3-A draft restores exactly the other nine on the current
parent, with all existing atoms and bonds retained. Keep the default
water reassignment separate from the explicitly detached mode during
redocking. Both need comparison on the corrected chain.

[Native reaction graphs](grant-graphs.md) cover the union of two
patent panels. All 66,700 shifted role observations per build have an
aromatic assignment. The [mapped H check](grant-hydrogens.md) matched
9,024,672 tuples per run. Each repeated with both assertion settings.
The [six additional PubChem windows](pubchem-intervals.md) repeated
on 1,071,596 development records. Preserve both ambiguous records,
all 33 angular ties and the 828 atom-field differences. Leave the
265,698 reserved records outside performance and comparison work.

The [radial model](cube-svr.md) exercises exact kernel powers,
training order and off-grid predictions. Doubling gamma made the
calculated and returned values differ by 0.015625. No tolerance or
accepted reference changed. All new studies remain development data.

Both jobs on [d206421](https://github.com/ManuelSe/ocl-rs/actions/runs/52957516492)
passed. All 3,291 tests replayed. Method reach and mutation evidence
matched. The only line counter differences were in the worker wait
loop in ExhaustiveFragmentsStatistics at lines 174–176. In the new
local batch, all 3,294 portable outcomes matched tree b00f31fb.
The 13 newly included verification scripts cover 43 unit tests and
all 32,768 six-vertex graphs. The eight existing grant tests and three
SVD checks passed separately in the comparison environment.

## December 31 mixture boundaries

The [sampler](mixture-draw.md) selects a zero-weight point mass
on an exact zero. The corrected expectation fails at the intended
assertion on all six uncorrected samplers. The isolated change,
updated pool and combined tree bfcbb790 pass. Positive thresholds
at exact grid values change seeded results. Keep the S1-A item
inside the existing S2-A proposal. The original revision had no
approval when it was replaced. No upstream branch was changed.

The [closest pair audit](fast-pair.md) found two failures in the
package-private FastPair helper. Each partial change corrected its
own rows. A full scan accepted all 1,557,144 results after both changes.
The low-impact S1-A proposal remains local. All 449 heads integrated
in four orders. Keep the pin and proposed outcomes separate. The
combined tree for the candidate replay is ee6733c6.

The [hosted replay of 54d8d3d](https://github.com/ManuelSe/ocl-rs/actions/runs/52952508792)
verified 3,287 tests and matched reach, scope and mutation evidence.
For the new combined candidate, the first Challenge JVM hit its
120-second wall limit while docking workers were active. After giving
background work lower priority and pausing new searches near the end
of that group, the unchanged run completed. All 3,290 portable outcomes
matched. Keep this resource contention in mind for local replays.

## December 31 mapped patent records and docking ties

In the [patent methine panel](grant-stereo.md) 26,414 local assignments
were compared across reaction sides in 20,849 records. All 158,484
role and stage comparisons per build and mode passed. The 16,407
combined-tree differences in raw traces were confined to post-export
index order and compensating parity changes. Product grouping leaves
9,563 records with a reactant or agent composition in the reserved
fifth. Do not promote this panel to participant-disjoint validation.
The complementary [ring test](ring-methine.md) exercises the virtual H
and position of a ring-opening neighbour. The [alkene study](grant-alkenes.md)
covers 3,421 pairs including conjugated systems. It checks 27,368
observations per run. Both studies repeated byte for byte within builds.

For the [docking tie study](dock-ties.md) all nine starts on the pin
have equal alignment RMSD. All 84 triples are admissible. The combined
tree permits only two. Recover the selected set before comparing scores.
A maintained encounter order controls the variation. The public search
does not promise a particular tie order. No new deviation was registered
for these studies.

The [hosted run for d09c388](https://github.com/ManuelSe/ocl-rs/actions/runs/52948309346)
passed both jobs. The downloaded artifacts replayed 3,286 tests.
Reach and mutation reports matched. Scope differed at the fragment
worker wait loop in ExhaustiveFragmentsStatistics, lines 174–176.
Keep both captures. No entered public method changed.

## December 31 matrix dispatch

The [Gram panel](gram-operator.md) compares 560 multiplies with
independent row or column dot products. The [dispatch audit](dispatch.md)
prompted direct tests of inherited Matrix methods. The previous
factory object reached overrides. Keep the package access helper
under tests. Extending mutation origin checks to package-private
classes preserved the check on the exact failing assertion.

The [hosted replay of 0c2f204](https://github.com/ManuelSe/ocl-rs/actions/runs/52938520032)
confirmed 3,281 tests and 168 mutations. Scope, reach and mutation
artifacts matched locally. The [hosted replay of 0f315f8](https://github.com/ManuelSe/ocl-rs/actions/runs/52943954752)
confirmed 3,283 tests with matching scope, reach and mutation reports.

## December 31 PubChem and isotope symmetry

The [first PubChem interval](pubchem.md) yielded 359,715 development
records and 85,114 reserved records. Three builds agreed in both
assertion modes. Preserve the eight source order conflicts and the
four singlets specified through carbon valence. The [stereo study](pubchem-stereo.md)
retains both interpretations of the wedges. The original radial rule
disagreed at 325 sites. The angular check agreed at 123,270 and left
one coincident direction unresolved. A second toolkit gave no label at
125 sites. The atom parity field differed from the Java label at 76.
These overlapping counts describe source and interpretation questions.
No new submission was created.

The [alditol panel](alditols.md) checked 2,046 marker words through ten
sites, including both labelled ends, label removal and decode. Test the
frozen PubChem rules in other CID intervals before drawing broader
conclusions. The held-out partition remains closed.

## December 31 protein configuration and pose checks

Apply [pdb-020](pdb-residue-stereo.md) before [#327](https://github.com/Actelion/openchemlib/pull/327).
In both 3PTB formats, 70 of 223 residues inherit relative stereo.
The limit in #327 alone rejects the protein in ten of ten assembly
paths. Clearing relative groups on the residue copy restores all ten
with the limit intact. The review app displays the dependency.
The [crystal assignments](crystal-pose.md) and [neighbour checks](crystal-contacts.md)
use the same public files. No held-out structure was used.

[Constrained moves](constrained-pose.md) check every lock combination
on a five-rotor chain. The [MMFF panel](mmff-plane-atlas.md) supplies
an additional witness to mmffparam-001. The [release rehearsal](release-inputs.md)
rejects 14 additional stale packets by comparing role inputs and
class-level coverage with the independent execution record.

## December 31 paired reactions, polar sites and rendering

[Mapped methyl labels](ccd-methyl.md) reproduced two known pin
discrepancies. The two isolated fixes affected different paths. With
both applied, all 4,608 paths matched and the capture agreed byte for
byte with upstream and the combined proposals. The [CCD replay](ccd.md#december-31-combined-proposal-replay)
also retained ordered atom and bond data on all 41,857 development
records. The reserved partition remains unused.

The [polar image](polar-image.md) checks twelve complementary sites
in a synthetic cavity. The [headless renderer](cell-depiction.md)
adds 18 direct mappings. A [queue test](mutations.md#december-31-polar-drawing-and-queue-controls)
forces an empty poll with exactly one pair left, reproducing the branch
seen in the previous hosted run. The [preceding method panel](method-panel.md#december-31-fragment-worker-windows)
matched every additional fragment worker pair. The first challenge
run with the polar suite hit its 120-second limit. The rerun uses
the existing separate ray-casting JVM with the same time limit.

The [hosted run for 6f9be39](https://github.com/ManuelSe/ocl-rs/actions/runs/52931126256)
timed out in the instrumented test fork. With [three ordinary
forks](run-evidence.md#coverage-jvms) on the expanded panel, all
3,272 local tests and all 116,738 JaCoCo line counters agreed with
the unsplit run. Both jobs passed on the
[hosted rerun](https://github.com/ManuelSe/ocl-rs/actions/runs/52935907725)
at 74ab504. The downloaded evidence replayed with matching scope,
public reach and domain mutations.

## December 31 labelled trees and fragment queues

The [labelled tree panel](labelled-trees.md) compared 1,708,416 carbon-13
edits against 1,470,276 rooted identities. Both assertion modes and
the combined proposals agreed at every size. CI uses smaller prefixes.
The [new workload](domain-benchmarks.md#repeated-edits-in-v5) checked
128 edit and restore cycles per worker batch. The 36 JVMs passed the
report checks, with variation warnings in four workloads.

[Hosted run 52926718918](https://github.com/ManuelSe/ocl-rs/actions/runs/52926718918)
replayed 3,253 tests at ae8939a. Only the fragment coordinator and worker
poll branches differed in scope. A [deterministic producer](mutations.md#fragment-arrivals)
now exercises the worker retry and detects premature termination.
[Run 52928489271](https://github.com/ManuelSe/ocl-rs/actions/runs/52928489271)
replayed 3,265 tests at 1771ac6. Only SimilarityMulticore lines 309–310
differed. A separate two-worker barrier reproduced an empty poll on the
final pair with one correct result. Both runs matched local reach and
mutation summaries. The [method panel](method-panel.md#december-31-classifier-and-anchor-windows)
at 1771ac6 also replayed identically.

## December 31 classifier and complexity boundaries

Three [classifier result fields](classifier-output.md) were checked
on ten builds. The registry writer collapses the 24-bit input range
to 25 distinct values. All 16,777,216 were preserved by the logical
shift. A separate comparison of 504 public calls per build confirmed
that only the predicted fields changed. The [short-table check](complexity-window.md)
found that −10000 enters the score when no three-point slope is
available. All 48 fitted controls were bit-identical across seven builds.

The [anchored group test](meso-anchor.md) adds 1,056 cases to
canonical-010. On both builds the decoded alternatives matched the
predicted sets. Only the pin split equivalent inputs. The classifier
proposal and complexity fix are pending review in the local app.
All 447 open and pending proposals merged cleanly against 46b34fc3,
including 491 overlapping pairs and both squashed orders. Merge
compatibility alone cannot establish semantic independence.

The [3,253-test method panel](method-panel.md#december-31-base64-windows)
replayed identically. The new 3,265-test suite adds cases to previously
exercised public methods. Five further domain mutations include two
pairs that share a witness method. The runner checks each change
separately. A duplicate Python test definition with the same body
was removed and a separate negative control added for canonical-010.

## December 31 priority and transport checks

The [spiro panel](spiro-priority.md) checks 896 assignments including
128 isotope edits. [Mapped reactions](reaction-priority-shift.md)
include 256 cases where a change of descriptor alone would give the
wrong answer about inversion. The independent readback covered 3,072
participants per build. Both panels were constructed for development.

The [PNG transport checks](mmp-images.md) reproduced an incomplete
checksum in five of seven public exports. Closing the encoder retained
every byte. The unapproved JSON draft was expanded as mmp-group-015.
The updated [method panel](method-panel.md#december-31-export-call-sites)
distinguishes calls from drawing initialization and from the test.
The first verification rejected a reflection-only control. A public
decoder comparison restored explicit coverage.

Hosted replays of [7c93b55](https://github.com/ManuelSe/ocl-rs/actions/runs/52642287077),
[dacaefb](https://github.com/ManuelSe/ocl-rs/actions/runs/52643841325)
and [4b90540](https://github.com/ManuelSe/ocl-rs/actions/runs/52644211354)
passed 3,235, 3,237 and 3,237 tests respectively. Reach and mutation
reports agreed. The latter two scope reports differed at the worker
poll on lines 174–176 of ExhaustiveFragmentsStatistics. The
[scheduled scan](https://github.com/ManuelSe/ocl-rs/actions/runs/52744939224)
found 185 commits through 46b34fc3, 71 direct changes, 462 transitive
impacts and no resource changes. The pin remains fixed.

## December 30 indexed search attribution

The [four indexed-search windows](method-panel.md#indexed-search-and-conditional-references)
reproduced all 24 predicted omissions on the pin in both orders.
The combined fixes activated the two guarded match-list calls.
Two [unmapped audits](unmapped-audit.md) on the 3,237-test capture
agreed on 465 indirect entries, 1,266 unentered and 148 without counters.

The [hosted replay of 70c0506](https://github.com/ManuelSe/ocl-rs/actions/runs/52640911708)
passed 3,235 tests. Reach and mutation reports matched local results.
Scope differed at seven polling and waiting lines in
ExhaustiveFragmentsStatistics, RunBondVector2IdCode and SimilarityMulticore.

## December 30 canonical replay and ring sizes

The [mapped NCI round trip](nci-round-trip.md) passed for both
coordinate settings in both record orders. All 14,997 checks of
table reversal preserved IDCodes. Decoding changed bond orders in 916
records. Every change belonged to one of 989 alternating cycles with
no change in local order sums. The eight valence cases remain open.
Five test methods exercise the comparator and reject corrupted inputs.

The [cycle space check](cycle-span.md) distinguishes incomplete
enumeration from incorrect minimum sizes. The union of the two raw
lists missed 24 cyclic bonds across 12 records. Both ordinary ring
helper runs agreed with independent graph distances on all 1,095,286
heavy atoms and 1,177,205 bonds. All 41,857 records ran on the pin for
minimum sizes. The raw lists for 17 earlier timeouts used the guard.

The separate [small-ring flag](cycle-span.md#separate-small-ring-flag-check--ring-006)
was false on 26 triangle bonds across five records. The ring-006
draft is pending at S2-A. Both the isolated and combined changes
resolved all 32 observations, preserving every minimum size.
The app tests passed for 676 pending entries at two widths. The
registry includes the reproducer and a separate control for an
eight-membered ring and a chain. All nine helper preparations gave
the same mismatch on the parent and agreed with the triangle on the
correction. The 445-head integration also passed the earlier 3,234
portable checks before this pair was registered.

## December 30 paired paths and cached entries

The [three-rotor comparison](three-rotors.md#december-30-paired-paths)
found different sector sequences in every seed pair. Distinct sectors
changed in 561 pure and 2,222 adaptive pairs out of 12,288 each.
The same 116 seeds contributed every matched endpoint difference
above 0.05 Å in both strategies. Keep these exploratory measurements
separate from the original slot screen and from physical populations.

All 8,052 signatures had a [stable match](method-panel.md#december-30-cache-checks)
in two identical panel reports. The 922 unmatched pairs were unchanged.
In fresh JVMs all eight charge tests entered the table factory. The
[NCI input check](nci-edges.md) matched 82,157 written atom labels
and charges and 84,488 bonds across all three readers. The
[metal cleanup comparison](nci-readers.md#raw-warnings-and-metal-cleanup)
distinguishes a ninth raw warning on 3432 from the eight unresolved
sanitization failures.

The [hosted replay of fc78840](https://github.com/ManuelSe/ocl-rs/actions/runs/52638182996)
passed 3,235 tests. Reach and mutation reports agreed. Scope differed
at the empty queue check and wait in SimilarityMulticore, lines 309–310.
The first local verification of the paired paths stopped at a missing
report link. Adding the generated aggregate before verification resolved
it. The six path controls and the full verification passed on rerun.

The [hosted replay of d480523](https://github.com/ManuelSe/ocl-rs/actions/runs/52635569613)
passed all 3,231 tests. Reach and mutation reports agreed. Scope
differed at worker completion and empty queue checks in
ExhaustiveFragmentsStatistics, RunBondVector2IdCode and SimilarityMulticore.

## December 30 enhanced stereo and quinone recovery

On the [CDX panel](cdx-enhanced-stereo.md) Indigo rejected all 130
OR molecules on the parent and read all 250 molecules on the isolated
correction. The 250 reaction checks covered property values. The
combined comparison agreed. No proprietary ChemDraw run was performed.
The previously submitted radical correction also covers the new chiral
radical case. The OR correction is pending review.

The [quinone comparison](quinone-orders.md) recovered both carbonyls
in all 6,080 trials with supplied bonds. With inferred bonds 4QS gained
an oxygen pair in all 32 orders. The synthetic ortho example changes
formula with atom order. The proposed scoring alternative also favored
oxidation for a distorted diol, so no change is recommended pending
review of the chemical rule. The [NCI reader comparison](nci-readers.md)
agreed on the checked graph features of all 4,999 records in each order.
Keep the eight sanitization differences open.

All 3,235 tests passed and 3,234 portable outcomes matched the combined
proposals. The initial quinone mutant selector also matched commented
source. Targeting the unique minimum score declaration resolved the
ambiguity. The full rerun detected all 153 mutations. Repeated
[unmapped audits](unmapped-audit.md) agreed on nine new indirect entries.

The [hosted replay of d594c26](https://github.com/ManuelSe/ocl-rs/actions/runs/52633655403)
matched local reach, mutation and scope reports for all 3,229 tests.

## December 30 singular values and spiro rings

The [numerical study](svd-panel.md) repeated all 937,787 matrix
comparisons. The proposal resolved 234,961 decomposition failures and
retained all 516,289 well-separated full-rank results exactly. Raw
back substitution still differs from the numerical pseudoinverse
on 252,869 deliberately difficult inputs. None of the previously
passing raw results regressed. With explicit caller-side truncation
all basis comparisons passed. A first candidate broke 12 raw solves.
A wider guard suppressed a genuine small column. Both are now tested.
The proposed change remains pending review.

The [spiro comparison](spiro-rxn.md) exercised 2,304 records and
rejected 25,344 substitutions on each build. Both child session
captures from d594c26 were also byte-identical.
The first verification process still used the previous registry
count. The registry guard and review digest were refreshed and
verification restarted.
Verification passed 3,231 tests and detected all 152 mutations. The
combined build matched all 3,230 portable outcomes.

The [hosted replay of f586e5b](https://github.com/ManuelSe/ocl-rs/actions/runs/52631586765)
matched reach and mutation results for 3,224 tests. Only worker
polling in ExhaustiveFragmentsStatistics lines 174–176 and
RunBondVector2IdCode lines 78–79 differed.

## December 30 mapped rings and process attribution

The [cyclic RXN comparison](cyclic-rxn.md) checked 3,072 records on
11 paths. Of 864 substituted products, 72 had the expected unmapped
identity even though the assigned sites were exchanged. All substitutions
were rejected. The [relative stereo cycles](fragment-cycles.md) extend
an existing canonical split. All decoded alternatives were preserved.

The [child process study](child-sessions.md) identified seven signatures
outside the static test map. The [unmapped audit](unmapped-audit.md)
located five chemistry routes. New tests entered all five and three
further callback methods. One audit was started while the mutation
build was replacing its generated classpath file. Both repeats after
the rebuild agreed exactly.

Verification passed 3,229 tests and detected 151 mutations.
The combined review build matched 3,228 portable outcomes.
The [closure mutation](mutations.md#chemistry-routes) survived a
round trip and was caught after checking both written directions.

## December 29 ring identities and attribution controls

The [ring study](ring-inventory.md) compared complete identities against
126,941 independently enumerated cycles. The capped collection missed
cycles on 86 graphs. JGH and 60C exceeded ten minutes in both pin orders.
The overlay completed all 14 longer retries and matched all ten completed
pin results. The reserved partition remains untouched.

Two [full panels](method-panel.md) agreed byte for byte, including
positive matches for all four previously missing signatures.
Verification passed 3,224 tests and detected 147 mutations. All 3,223
portable outcomes matched on the combined review tree. An early document
check found an incomplete link during preparation. A coverage fork later
timed out under concurrent load. After separating the runs and retrying
the report copy, the unchanged test suite completed within its deadline.

The [hosted run for 4392711](https://github.com/ManuelSe/ocl-rs/actions/runs/52626030186)
replayed 3,220 tests. Reach and mutations matched. Only polling at
SimilarityMulticore lines 309 and 310 differed in the scope comparison.

## December 29 individual test and process attribution

The [full panel](method-panel.md) produced byte-identical reports on
two complete runs. It found matches on 8,046 signatures
in both orders. Two new tests cover 4,096 input pairs for squared
distance and 49 ordered donor comparisons. Six [new mutations](mutations.md#attributed-methods-and-boundary-values)
were detected at their required assertions. The full run passed
3,220 tests and detected all 143 mutations. The four supplementary
marker hits without an ordinary match need positive controls.

The first combined comparison overlapped the mutation rebuild.
Two FormatCallbackTest results changed. Both passed in isolation.
Omitting the nested callback classes in a temporary directory reproduced
two class loading errors in precisely those methods. The original run
did not retain the exception types. The diagnostic rerun and the regular
[comparison](correction-checks.md) after the build each matched all
3,219 portable outcomes on 91a51bae. Avoid rebuilding the pilot during
a comparison. No expected result or time limit changed.

The [hosted replay for 7e537ec](https://github.com/ManuelSe/ocl-rs/actions/runs/52622789209)
matched all 3,218 tests, reach and mutation records. Branch and line
counts varied at worker polls in SimilarityMulticore and RunBondVector2IdCode.

## December 29 paired test evidence and graph decoding

All 489 public callables across 48 dependency-free components had a
[matching test](method-windows.md) in both orders. Keep the 26 unmatched
pairs separate. The [graph decoder](four-site-bridges.md#replaying-the-independent-graph-audit)
reproduced the independent adjacency and SMILES digests. The
[MMFF and prediction checks](leaf-behavior.md) caught all 18 changes.
The eight selected existing tests caught 13 of those. The
[atomic storage](atomic-float.md) and [forest](tree-forests.md)
controls add four integrated tests.

Verification first rejected stale API attribution. The first revision
also moved an existing forest exception site. Preserve line 116 and
its accepted failure by keeping the new control in its own test. The
inventory generator rejected the missing AtomicFloatTest registration.
After registration and regeneration, the suite passed all 3,218 tests.
The [hosted run for 38281e8](https://github.com/ManuelSe/ocl-rs/actions/runs/52619197890)
replayed 3,214 tests. Its reach and mutation evidence matched. Only
worker polling in ExhaustiveFragmentsStatistics and RunBondVector2IdCode
differed in the line and branch comparison. No gate exception was approved.

## December 29 bridged identities, mixed configurations and search

The [equal bridge study](four-site-bridges.md) passed in both index
orders. Independent review reconstructed all 184,251 decoded graphs.
The [mixed reaction comparison](mixed-rxn.md) passed all 16,896 path
checks per build and rejected all 99 additional controls. The
[search panel](pose-search.md) passed both modes and caught ten
deliberate changes. The rotation comparison intentionally fails on the
pin at 3,457 later rotations and passes with #220 alone. No upstream
finding was added and no reference value changed.

An initial integration run was stopped when the new probe used an
existing filename. The original BridgeCorpus was restored byte for
byte and both of its controls passed. The new FourSiteBridges probe
reproduced the captures. Both external reports were compared again
after restoring numeric ordering of the histogram keys.

## December 29 isolated calls and pose paths

Two [receiver captures](receivers.md) matched byte for byte. Seven
isolated tests account for the other five declarations. The two
intentional matrix exceptions remain visible. Both [pose schedules](pose-paths.md)
gave identical observations across 131,072 frames. The 144 frequency
bounds passed. The quaternion issue in #220 affects subsequent
rotations on the pin even when scoring agrees. All five receiver and
four pose control tests passed. The [hosted run for 30c552a](https://github.com/ManuelSe/ocl-rs/actions/runs/52613555962)
replayed all 3,214 tests with equal reach, mutations and scope.

## December 29 receiver evidence and stereo follow-up

The [observed receiver report](receivers.md) adds per-test evidence for
abstract declarations. Explicit and entered totals are unchanged.
The [eight-leaf panel](relative-mirrors.md#eight-leaf-challenge-and-revised-ranking)
found no new failures on the revised isolated and combined builds.
Only canonical-group-010 revision b91ead6a is available for approval.
Five isolated round-trip failures also occur on its parent and disappear
with the tied-rank part of #329. Mask 255, key 105 retains an unresolved
group inversion difference. The combined comparison timed out under
concurrent workloads and passed alone within the same 120-second budget.
The [eight-step docking plan](pose-paths.md) was committed before collection.

## December 29 relative mirrors, external records and benchmarks

The [relative mirror panel](relative-mirrors.md) checks 3,072 drawings
against 24 expected configurations. The revised canonical-group-010
includes chirality-005. The first revision was held when independent review
found new round-trip failures on larger trees. See the revision above. Of 366 drafts, nine are
S3-A. The [integration review](review-groups.md#december-29-mirror-partners)
records the exact tree and scope. No upstream approval was inferred.

The [external reaction panel](alkene-rxn.md) passed on 768 records
including 576 changes of configuration. The [MMFF94 benchmark](mmff-benchmark.md)
reproduced the checksums on both 30-JVM runs. Timing remained variable.
These checks are separate from the fast suite. The [hosted evidence for
2139492](https://github.com/ManuelSe/ocl-rs/actions/runs/52588190179)
replayed all 3,214 tests. Public reach and mutation reports matched.
Worker scheduling affected branch counts in ExhaustiveFragmentsStatistics
and RunBondVector2IdCode.

## December 29 detached release checks

The [release rehearsal](release-checks.md#field-level-rehearsal) now requires
current inputs, attributed calls and mutant witnesses supplied separately.
Run `python3 scripts/test_release.py` for all 39 tests. The documented
example rejects all 5,433 field changes, including the three omissions
previously accepted. These synthetic tests do not verify a real reviewer
or authorize the port.

## December 29 edits before repaint and atom order

[Editor undo](review-editor.md) before the first layout exposed a failure
in the earlier combined change. Both assertion modes now pass all 216
sequences. Review the [four revised drafts](review-groups.md#december-29-layout-and-order)
together with the separate docking and descriptor controls. Of 367 pending
drafts, ten are S3-A, including molfile-003 which remains held against #280.

The [directional torsion census](torsion-pairs.md) found 227 inverse-only
keys. Keep the original COD inputs and defaults pending scientific review.
Different histogram sources alone do not establish an implementation fault.

## December 29 group ranking and mirror sampling

The [OR list](or-group-ranking.md), [equal ranks](equal-group-ranks.md)
and [pending parity](relative-parity-order.md) changes are one S3-A
proposal. Each can affect persisted canonical keys. The [review
record](review-groups.md#december-29-stereo-group-ranking) records the
tested combinations and approval restrictions. More complex nested
mirror cases remain open. Reviewers should consider ID migration.

The [single-row intervention](inverse-results.md) reproduced exactly
twice and passed all 48 comparisons. Keep the original 18 failures
open. The evidence does not justify revising the reference resources.
The MMFF preparation proposal is held pending joint verification
with the report correction. No upstream submission was made.

[Hosted run 52582612858](https://github.com/ManuelSe/ocl-rs/actions/runs/52582612858)
replayed 3,200 tests at 95b1f84. Public reach and mutation reports
were identical. Line hits differed in worker polling at
ExhaustiveFragmentsStatistics 174–176 and RunBondVector2IdCode 78–79,
busy-pool scheduling at MulticoreExecutor 101 and 108–110 and
the RandomForest error branch at 576. No scope sign-off is inferred.

## December 29 ring search and classification retries

The [ring traversal](ring-walk.md) change recovered 16 of 17 CCD development
timeouts without changing paired observations. JGH remains slow. A separate
graph calculation shows why a reported maximum from the capped collection
cannot be treated as exhaustive. The [classifier](reaction-classification.md)
proposal combines storage, registration and retry handling. The original
classifier draft remains blocked. No accepted output was changed.

Initial worktree tests exceeded the 120-second fork budget under load.
The central run found a parameterized selector mismatch and four
unmapped methods in the retry suite. Using a per-test directory field
and a shared child entry path restored test discovery and API mapping.
The original three retry failures remained the same apart from source
line numbers. The repeated central verification passed.

The [assembly](assembly-order-paths.md) and [matcher](flex-match-paths.md)
probes cover dependent changes. See the [review record](review-groups.md#december-29-assembly-and-classification)
for the tested combinations. Continue with independent scientific review,
especially the scope of the ring limit and the metal contact heuristic.

[Hosted run 52576464273](https://github.com/ManuelSe/ocl-rs/actions/runs/52576464273)
replayed 3,194 tests at b3cbe26. Method reach and mutation summaries
agreed with the local reports. Branch hits differed on RandomForest
line 576 and SimilarityMulticore lines 309 and 310.

## December 29 pose order and selection dependencies

[Docking](ligand-order.md) can move a hydrogen after a conformer has
already recorded the coordinates. The reviewed copy preserves the
atom and bond mapping on 28,800 cases. A detached pose requires
subsequent edits on its own conformer. The proposal is S2-B.
[Selection and extraction](selection-contacts.md) must wait for
[PR 292](https://github.com/Actelion/openchemlib/pull/292). The
app blocks approval and publication without a matching merge receipt.
Existing SMARTS, reaction search and molfile-003 holds continue.

[Vector interactions](intvec-interactions.md), [matrix paths](matrix-comparison-paths.md),
[feature counts](feature-weight-paths.md), [walker state](walker-sequences.md)
and [catalog labels](alert-catalog.md) have isolated controls.
The [group record](review-groups.md#december-29-ordering-and-selection)
distinguishes tested interactions from policy choices.
Hosted [0be71d7](https://github.com/ManuelSe/ocl-rs/actions/runs/52570025765)
passed 3,184 cases. The replay matched reach and mutation totals.
Polling paths in ExhaustiveFragmentsStatistics and RunBondVector2IdCode
differed. Hosted [31952bc](https://github.com/ManuelSe/ocl-rs/actions/runs/52572502229)
also passed. All 3,187 cases replayed, with matching reach and
mutation summaries. RandomForest line 576 and SimilarityMulticore
lines 309 and 310 differed in the execution counters.

## December 29 row limits, coordinate fields and mirror sampling

[Fingerprint rows](fingerprint-tree.md) and [MOL2 round trips](mol2-coordinate-sweep.md)
were checked on the isolated groups and the combined tree. Only the
tested revisions were released for review. The [recursive SMARTS
change](smarts-recursive-modes.md) remains blocked. An ammonium salt
still satisfies an exact three-hydrogen query in the disconnected case.

The [mirror screen](handed-results.md) failed 18 of 48 comparisons.
Retain the failure for scientific review. All stereocentres were correct.
The two configurations have separate empirical records.

Hosted [2506242](https://github.com/ManuelSe/ocl-rs/actions/runs/52547189270)
and [154e328](https://github.com/ManuelSe/ocl-rs/actions/runs/52550077125)
replayed 3,174 and 3,180 cases with matching reach and mutation summaries.
Coverage varied on RandomForest line 576 in both runs and on
SimilarityMulticore lines 309 and 310 in the second run.

## December 29 destination reuse and metadata

[Visibility on reuse](visibility-destination.md) requires the current
mask and capacity. All 15,996 combinations passed on the pooled change.
[Interaction typing](interaction-sites.md) was checked through atom
assignment and contact scores. Carbonate order remains unresolved.
The [metadata groups](entry-metadata-review.md) include both first
item handling and missing dates. Hold the two SMARTS drafts while
hydrogen restrictions in recursive queries are being tested.

Hosted [a230b7d](https://github.com/ManuelSe/ocl-rs/actions/runs/52545412542)
replayed 3,164 tests. Reach and mutations matched. Only
SimilarityMulticore lines 309 and 310 varied.

## December 29 arithmetic ranges, reaction records and torsional moves

The first 3,180-case mutation run timed out after 40 seconds on
ShapeAlignmentAuditTest.centeredGaussianControl. Verification and
coverage had passed. The full mutation panel was restarted with the
same limit and inputs. The evidence check requires all 135 outcomes.

The [vector](vector-scale-review.md) and [matrix](matrix-location.md)
probes demonstrate why correcting only the variance can give an
impossible correlation. The arithmetic group includes the correction
for residuals left by the estimated means. Supplied means remain fixed.
The [RXN panel](rdkit-rxn.md) uses 224 synthetic reactions in 11 paths.
The [flexible movement screen](flexible-moves.md) checks 32,768 paired
blocks. Angles below −π were observed with correct physical positions.

[8753697](https://github.com/ManuelSe/ocl-rs/actions/runs/52543255581)
replayed 3,159 hosted tests. Reach and mutations matched. Only
RandomForest line 576 and SimilarityMulticore lines 309 and 310 varied.

## December 29 search order, copy operations and stereochemistry

[Search limits](reaction-search-interactions.md) now wait for two
matching corrections in the review app. [Markush queries](review-markush.md)
retain unrestricted alternatives. A separate molfile reader proposal
is required for lists that would otherwise create a false attachment.
[Mutation products](swap-sequences.md) pass all 732 applied checks with
the pooled fixes. A scoring callback can still see a different epimer.
[Flexophore copies](flexophore-copy-review.md) require three groups
together to retain the selected point data. The compact representation
has an independent correction.

[Relative stereo](relative-orbit-review.md) gives two encodings of
equivalent alternatives for the remaining 448 directed splits. No
general additional fix was established. [Conformer order](conformer-order.md)
passed 24 simultaneous checks across 8,192 seed blocks. The [offline
validator](release-checks.md) rejects contradictory observations of
the same test, input and case. No scientific review was inferred.

Hosted [86ad39c](https://github.com/ManuelSe/ocl-rs/actions/runs/52540709212)
replayed 3,153 cases with matching reach and mutations. Branch and
line hits varied only in SimilarityMulticore at lines 309 and 310.

## December 29 movable atoms and coordinate groups

[Movable searches](movable-match.md) gave 12 false hits and 72
misses in 576 cases. Correcting only the cached count increased
the false hits to 24. The pooled change returned all expected
matches without sorting the target. Eleven focused checks include
reuse after deletion and clearing. [Coordinate records](coordinate-group-order.md)
need both grouping changes for mixed water and metal input.
Ambiguous ties remain outside this check.

## December 29 masked copies, planar fragments and migration

[Selected bonds](masked-edit-paths.md) require both the full mask and
the omitted-wedge correction. A mask-only change can return a fragment
with inverted configuration. All 80 selected drawings agreed after
combining the changes. [Planar fragment storage](planar-fragments.md)
retained the IDCodes on 192 inputs. A crossed bond still leaves three
examples on the old encoding path. Keep the limitation explicit.

[Search key migration](tautomer-transfer-scope.md) needs a coordinated
index rebuild. Both cross-version directions missed the query's own
row 14 times in 26 searches. [Import review](review-import-paths.md)
raises RDfile header handling to B on a real truncated stream. Mixed
record policy keeps the pooled draft at S3-C. The app also holds
markush-003 while unrestricted alternatives are checked.

Hosted [0fa0ac8](https://github.com/ManuelSe/ocl-rs/actions/runs/52537446508)
replayed 3,151 cases with matching method reach and mutation results.
Branch hits varied on RandomForest line 576 and SimilarityMulticore
lines 309 and 310.

## December 29 pooled interactions and cyclic stereo

[Allene queries](query-axis.md) pass all 360 checks only with both
parser changes. Keep the molfile-003 approval hold pending resolution
of #280 and renewed review. A separate local hold on molecule3d-group-001
guards a moving-atom selection interaction under investigation.

[Sketch](sketch-interaction.md), [ODE](review-ode.md) and
[clipboard](chemistry-view-transfer.md) review retained S3-A. A popup
on a new reaction view reproduced another failure of the same empty
state. Include the event check under chemistryview-002. No system
clipboard or native menu was used. The [cyclic arm](cyclic-arms.md)
panel matched all 256 predicted classes on 2,048 drawings.

Hosted [efc931f](https://github.com/ManuelSe/ocl-rs/actions/runs/52534817601)
replayed 3,133 cases. Method reach and mutation evidence matched.
Local and hosted branch coverage differed only at worker polling in
ExhaustiveFragmentsStatistics and line 576 of RandomForest.

## December 29 transfer and benchmark checks

[Shape and Flexophore transfer](descriptor-transfer.md) reproduced
the two failures at the point of use. Coordinate corruption requires
regeneration. Coordinate the dense histogram reader and writer before
deployment. The dense examples were constructed to exercise the limit.
[Registry and synthon edits](review-reaction-streams.md) agree after
both fixes on new streams. Older streams can still lack a registry slot.
[Nitro and nested stereo](review-nitro-mirrors.md) retain S3-A on
synthetic records. These are local checks, without scientific sign-off.

The [stereo benchmark](domain-benchmarks.md) checks a prescribed
partition of 16 inputs. All 24 domain processes and report replay
passed. The machine was under load. Withhold scaling conclusions.
Hosted [126787f](https://github.com/ManuelSe/ocl-rs/actions/runs/52532328079)
replayed 3,104 cases with matching reach and mutation data. Coverage
differed only at lines 174–176 of ExhaustiveFragmentsStatistics, where
a worker can still be running when polled.

## December 29 relative stereo and graphics state

[Relative stereo](canonizer-api.md) retains 448 failed directed comparisons
out of 21,328 after the isolated change. All affected sites are identified
as stereocenters. Fresh and warmed helpers agree. The local experiment
exits nonzero and is separate from the passing characterization suite.

[Partial spectra](prediction-scales.md) now include seeded restarts.
[List edits](unique-views.md) distinguish sorted from insertion order.
[Graphics copies](wmf-copies.md) check the recorded coordinates, colors
and clipping of labels after switching contexts. Windows playback and
the intended indexing convention for list removal still need review.

## December 29 nested stereo and isolated processes

[Branched stereo](branched-stereo.md) gave the expected 256 identities
and 16 meso structures among 2,048 traversals, including mapped parities
on decode. [Reaction review](review-reactions.md) retained S3-A for
both registry reassignment and synthon assembly. The [one-by-one
library check](split-library.md) extends the latter through the public
file-writing path. Both reactant orders lose the labelled acetyl group
on the pin. This is an additional witness to syncreator-001.

[Child JVM coverage](child-coverage.md) now includes the isolated
workers. Separate coverage changes due to instrumentation from those
due to [drawing](swing-drawing.md), [format](format-callbacks.md) and
[numerical](sampling-and-mass.md) cases. A zero-width dotted stroke
remains a documented limit without a proposed change.

## December 29 MMFF ring, fragment and distance checks

[Charge-separated CCD molecules](ccd-mmff.md#charge-separated-pairs)
led to a [neutral fused-ring case](mmff-five-ring.md). The two ring
changes share one proposal rated S2-B. All 586 CCD pairs, 512
substituted azulene graphs and [1,500 additional fused inputs](mmff-fusions.md)
matched the independent comparator with fixed localized bonds on the
joint build. Default preprocessing retains differences, including 2BZ.
The default results remain failures. No physical energy or release
equivalence is inferred.

The [fragment editor and matcher](query-constraints.md) cases extend
the earlier query panel. The [distance checks](distance-matrices.md)
distinguish incorrect upper-triangle use, ignored small-matrix options
and reversed direct merges. The automatic hierarchy orders its inputs.

## December 29 query editing and physical checks

The [query editor](query-editor.md) checks use real Swing fields
and a test dialog host. Four changes share one proposal. The direct
and indexed ring boundary checks cover the matcher separately.
The [numerical panel](complex-and-gaussian.md) includes a review of
the zero-width fallback and zero-loss exit, which can affect later
random draws.

The [shape and histogram review](review-physical.md) retained S3-A
for both findings. Restoring all poses requires the existing rotation
correction as well as the atom-order fix. Rebuild affected old dense
histograms from their source coordinates. Both handlers advertise
version 5.0 even though the older reader rejects the new dense format.
No version decision or upstream approval is implied.

## December 29 editor and rank checks

The [editor re-audit](review-editor.md) caught a stereochemical
inversion in the original fix. The replacement preserved all 147
editor cases in isolation and in combination, with assertions both
enabled and disabled. Two more linked tests cover 72 ordinary and
16 query layouts. The original revision remains retired.

The [streaming and paired sort checks](paired-order.md) distinguish
incorrect cluster cuts on eight points from integer overflow at very
large indices. QuickSort and QuickSelect share one draft. The heap
change has separate review and controls. See [integration](review-groups.md)
for the combined result and the limits of the conflict checks.

## December 29 charged records and compound collections

The [ion panel](ccd-mmff.md#charged-results-and-retained-failures)
retains failures. The pin, release and parent gave the same 22 flagged
records among 542. Both the hydrazone fix alone and the merged proposals
through parserutils-002 remove one type discrepancy on A1H2Z. The 20
shared charge-total failures, ZZR typing difference and OKG typing
failure describe 21 remaining records because ZZR also has a sum error.

[Independent score and derivative checks](review-predictions.md)
support S2-A for both proposals. [Compound collections](compound-collection.md)
added eight cases. The first combined check detected two batch tests
that still expected the pin. The separate patch now switches those
expectations as well as the export example. No accepted observation
changed. See also the [synthetic power checks](release-checks.md#design-power-at-zero-difference).
No live review key or approval decision was introduced.

## December 29 transfer, parser, fitting and MMFF comparisons

Approval and submission of editorstereo-001 have been blocked after
an additional explicit-H case. A fresh input with H first and a chloride
spectator loses its assignment on the parent. The draft produces the
opposite assignment. This case is outside the combined suite below.
A clean merge does not resolve this regression. See the
[hold](review-groups.md#explicit-hydrogen-layout-hold).

Twenty cases extend [chemical transfers](chemical-transfer.md),
[local input](parser-input.md) and [Gaussian processes and
clustering](gaussian-process.md). The combined build reproduced 3,024
portable outcomes. A second check of PLS and alignment supports
S2-A for both. The 465 proposals merged on 46b34fc3, with all 556
overlapping pairs checked in both directions. The 76 live heads and
upstream base matched the review snapshot at 12:19 UTC.

[MMFF typing and charges](ccd-mmff.md) agreed with the comparison
toolkit on three neutral panels with 106,869 atoms in 2,945 development
records. No charged input is credited by those results. Eight new
[mutation checks](mutations.md) cover force-field and surface terms,
regression, classification of split values and distribution parameters.
The hosted run at 2f66c8c matched 2,975 tests, method reach, coverage
and 127 mutation results.

## December 29 transfers, two branch pairs and numerical summaries

The [clipboard](clipboard-formats.md), [neural](neural-regression.md),
[rank](rank-summaries.md) and [branch pair](dependent-centers.md) panels
added 30 cases. All 3,004 portable outcomes matched with the combined
changes. The first verification caught two partial test entries for
enumeration-004. The registry control now requires all three failures
together. The pin and the correction assertions stayed unchanged.

[Sketch](ccd-sketch.md) and [mapped reactions](ccd-rxn.md) add separate
development evidence. Fourteen Sketch identity differences remain after
the reader fixes. The 288 synthetic mapped records all passed with the
isolated fix for PR 248. Neither standalone panel contributes to JUnit counts.

Hosted replay of 1fea7ee reproduced all 2,917 tests, method reach
and 127 mutation results. Seven source lines varied. The hosted run
exercised the wait for fragment workers at ExhaustiveFragmentsStatistics
174–176 and an empty poll at RunBondVector2IdCode 78–79. Only the local
run exercised the empty poll at SimilarityMulticore 309–310. Keep
those scheduling differences visible in the source coverage reports.

## December 29 stereo, surface, model and library checks

Added 58 Java cases across seven panels. The comparison with all 461
proposals matched all 2,974 portable outcomes. The pinned run has ten
more primary findings and ten new related failures. The hosted evidence
for c4cea78 matched the local reach, scope and mutation reports.

The [combined replay](ccd.md#december-29-replay-through-build-461)
preserved all 41,857 ordered CCD development graphs. The independent
[transition calculation](rotor-transitions.md) agreed on 1,376,256
slots. These are development results. No reserved CCD record was used.
The subsequent two-pair extension to the enumeration draft is outside
this snapshot. See [review groups](review-groups.md#december-29-through-461-proposals).

## December 29 regression settings and external tables

[Model persistence](regression-settings.md), [sparse records](sparse-support.md),
[Swing inputs](swing-input.md) and [external torsion tables](torsion-resources.md)
added 36 cases. Five related failures are tied to primary findings.
The combined check initially failed the earlier LatentScoreTest
characterization. The pin still loses the setting. Only the separate
correction patch requires centering to survive the round trip.
All 2,916 portable outcomes matched after that change.

The [combined draft replay](review-groups.md#december-29-example-replay)
compared 712 example programs across 459 open and pending proposals.
The 2,842-test hosted replay for 3a66005 matched method entry and all
mutants. The sole difference in source coverage was the scheduling
branch in [SimilarityMulticore](similarity-coverage.md).

## December 29 distribution, color and delivery checks

The 39 additional checks cover [Gaussian and mixture laws](gaussian-mixture.md),
[highlight contrast](color-helper.md), [commands and dates](command-format.md)
and [queue completion](pipe-delivery.md). Eight related methods were
linked to four primary findings. The combined correction matched all
2,880 portable outcomes. All 127 targeted mutations were detected.
The hosted [2,804-case replay](https://github.com/ManuelSe/ocl-rs/actions/runs/52509430247)
matched all three detailed reports for d8b3300.

The [review groups](review-groups.md) reduced twelve existing drafts
to six alongside the new groups. The full tree stayed unchanged through
both rounds of pooling. The queue at this checkpoint covers 606 pending
findings in 375 proposals, including twelve S3-A proposals.

## December 29 chemistry views and fragment generation

The 38 new tests cover [drawing syntax](drawing-syntax.md),
[Swing chemistry views](swing-chemistry-views.md), [pharmacophore graphs](pharmacophore-graph.md)
and [fragment cancellation](fragment-cancellation.md). Eight secondary
observations are tied to four primary cases. All 2,841 portable results
matched the combined tree. Of 376 pending proposals, 12 are S3-A.
Review chemistryview-group-001 first. Copying two two-atom molecules
delivers just the last pair to the clipboard handler. Desktop transfer
after the handler boundary remains untested.

## December 29 editor layout and imported reactions

[Editor layout](editor-headless.md), [factorizations](dense-factorizations.md),
[dataset summaries](attribute-data.md) and [legacy variations](native-variation.md)
added 47 JUnit checks. Twelve additional observations are linked to four
primary findings. All 2,803 portable checks matched the combined proposal
tree. Review editorstereo-001 first. Two specified configurations can
collapse to one during an ordinary editor repaint.

The [parallel batch checks](parallel-fragments.md) cover mcsreuse-001
outside the primary JUnit count. The timing probe needs its own JVM.
The app includes this additional pending case and its paired control.
The [review groups](review-groups.md) cover 593 pending findings in
371 proposals. The 2,701-case hosted replay agreed on method entry.
A separate instrumented rerun reproduced the [two source-line differences](similarity-coverage.md).

## December 29 mirror and attachment checks

[Nested mirror matching](nested-mirrors.md) split two fully specified
structures into extra canonical identifiers. The isolated correction and
the 451-proposal comparison gave the same results for all 32,768 drawings.
This S3-A case is a priority for independent chemistry review.
An instrumented run exposed an empty exception trace. Running tests that
check stack frames in a separate JVM restored the evidence. All 2,757
tests and 127 mutation checks passed on the rerun.

[Scaffold exits](scaffold-exits.md), [flexophore creation](flexophore-wrappers.md),
[shape symmetry](shape-symmetry.md), [matrix arithmetic](dense-matrix-arithmetic.md)
and [file utilities](iocl.md) complete this 56-test increment. Three more
flexophore observations and two text encoding observations are linked to
their primary findings. All 2,756 portable outcomes matched the combined
proposal tree. Hosted evidence at dd1e101 replayed for 2,651 cases.

The [review groups](review-groups.md) cover 584 pending findings in
365 drafts at this checkpoint, including ten S3-A proposals. No acceptance
of generated science or approval of a proposal is implied.

## December 29 fragment selection and property calculations

[Solution masks](fragment-solutions.md), [matched pair exports](mmp-roundtrip.md),
[property methods](property-model-boundaries.md), [tree cuts](tree-cuts.md),
[diversity ranking](diversity-ranking.md) and [flexophore utilities](flexophore-utilities.md)
added 50 tests. Five additional failures were linked to the two MMP
property regressions. The child process percentile test now has a direct
two-row export control. All 2,700 portable outcomes matched the combined
build. Hosted evidence from 2fe6b97 replayed exactly for 2,595 cases.

The [review groups](review-groups.md) cover 579 pending findings in
374 proposals. Nine have S3-A priority. Check conflicts again after head
changes and retain the separate hold on molfile-003.

## December 29 selection and training

[Nearest neighbours](combination-grids.md), [SOM](som-training.md),
[descriptor clustering](descriptor-clustering.md), [regression points](regression-points.md),
[delimiter handling](string-functions.md) and [fragment peaks](fractal-dimension.md)
added 56 tests. All 2,650 portable outcomes matched the combined code.
Two additional delimiter failures are linked to one proposal. Five
child-process tests originally lacked a mapped call. Parent-side
controls now check the graph size, map dimensions or input similarity
directly. Keep subprocess coverage separate from measured entry.
Hosted evidence from 21774e9 replayed exactly for 2,564 cases.

The [review groups](review-groups.md) cover 567 pending findings in
366 drafts. Recheck remote revisions before submitting approved changes.
Earlier isolated torsion and property changes can interact numerically.

## December 29 validation splits and query bonds

[Regression validation](pls-validation.md), [SMARTS and graph paths](path-and-query.md),
[PDB parsing](pdb-sections.md) and [synthon ranking](synthon-ranking.md)
added 31 tests. All 2,594 portable checks matched the combined build.
Both comparison builds matched after the comparison script was corrected
to accept a batch with tests and no proposed corrections. Verification
was restarted after the missing PLS evidence page was added. Hosted
evidence from 1e5ee4d replayed exactly for 2,519 tests. The two mmCIF
proposals shared a conflicting edit, resolved inside one file handling
draft. Review the highest priority [PLS case](pls-validation.md) first.

## December 29 sampling and alignment

[Generation](generation-limits.md), [coordinates](coordinate-overloads.md),
[fragment estimates](fragment-statistics.md), [fingerprint words](descriptor-words.md)
and [feature overlap](shape-feature-overlap.md) added 45 tests. All 2,563
portable results matched the combined build. Three additional checks for
feature overlap were linked to the same correction before the release and
snapshot comparisons were repeated. Preserve the separate strict methane
diagnostic. The hosted evidence from aef63df also replayed exactly.

## December 29 coordinates, diagnostics and histograms

[Partitions](structure-partition.md), [Molecule3D](molecule3d-utilities.md),
[diagnostics](diagnostic-tables.md) and [histograms](flexophore-entities.md)
added 19 tests. All 2,518 portable checks matched the 445-head build.
The comparison builds matched their expected results. The [CCD shape
study](ccd-shape.md) checked a further 2,560 cases. Preserve the
compatibility warning for dense records. Earlier readers reject them.

## December 29 ensembles, shape and chemical space

[Torsions](torsion-choices.md), [Flexophore](flexophore-creation.md),
[shape](shape-handler.md) and [reaction libraries](chemical-space.md)
added 27 tests and six characterizations. The unchanged release and PR
parent matched their expected results. All 2,499 portable checks passed
on the [combined tree](review-groups.md#drawing-structure-and-reader-consolidation).
The [nitro study](aromatic-resolver.md#re-encoded-ccd-nitro-groups)
distinguishes re-encoded records from explicit-bond controls.

[Hosted run 52487762452](https://github.com/ManuelSe/ocl-rs/actions/runs/52487762452)
at 524a3cd passed. Downloaded evidence replayed all 2,454 tests using
that revision. Reach, scope and domain mutation reports matched.
The [three-rotor protocol](three-rotors.md) was fixed before collection.
The [two passes](three-rotors.md#december-29-development-result) subsequently agreed byte for byte.

## December 29 reaction seeds, similarity and CCD

[Seeded mapping](reaction-seeds.md), [node scores](node-similarity.md)
and [structure lookup](structure-lookups.md) added 19 tests and three
characterizations. The [440-head integration](review-groups.md#reaction-seeds-and-similarity-queries)
passed 2,472 portable checks. Both comparison builds matched their
recorded outcomes. Nine replay tests and
`python3 scripts/run_evidence.py reports/local` passed.
The [CCD panel](ring-shortcuts.md#ccd-development-records) found
206 affected development records and seven unresolved long retries.
This extra comparison is outside the portable suite.

## December 29 graph, docking and evidence

The [ring](ring-shortcuts.md), [containment](subsumption.md),
[local geometry](rule-geometry.md) and [docking](dock-preparation.md)
panels added 19 tests. Four new characterizations and a second
IdoScore witness were confirmed. The first combined challenge timed
out after 120 seconds. Moving the new ray checks into the existing
ray JVM resolved the timeout on both builds. The comparison release
and parent matched their required outcomes. The [437-head check](review-groups.md#receptor-conformation-and-graph-checks)
includes all 76 open PRs and 361 pending drafts.

The [replay checker](release-checks.md#replaying-a-downloaded-java-run)
verified both preceding hosted runs. The local artifact passed all nine
checks. The [one-line coverage variation](rigid-fragment-state.md#worker-coverage-on-ci)
was consistent with the existing queue race.

## December 29 records, shape and depiction

[ODE identity](ode-records.md), [point geometry](point-contracts.md),
[atomic overlap](atomic-overlap.md) and [headless depiction](abstract-drawing.md)
added 21 tests. Three new characterizations and two previously known
effects were reproduced. All 26 remaining accessible depiction signatures
were called. The [combined build](review-groups.md#ode-rows-and-structure-selection)
matched 2,434 portable results. The first coverage process was interrupted.
A fresh coverage run completed. The comparison release and parent both
matched their expected outcomes.

## December 29 search, layout and optimization

The 22 tests in [reaction search](reaction-search-boundaries.md),
[template placement](coordinate-templates.md), [docking derivatives](dock-cartesian.md)
and [projected minima and fragment storage](projections-and-subsets.md)
add four characterizations. The release, the unchanged comparison parent
and the combined build matched their respective outcomes. The [group
check](review-groups.md#search-docking-and-additional-groups) covers
431 heads, including all 76 open PRs. There are 355 pending proposals,
119 of them grouped. The hold for PR 280 remains active.

Both hosted jobs [for 089ff0c](https://github.com/ManuelSe/ocl-rs/actions/runs/52482060247)
passed. The artifact listed 2,392 passing tests and matched the committed
reach and domain mutation reports. The table below covers later local work.

## Earlier December 29 checkpoint

[Direct delocalization](aromatic-resolver.md) and [reaction participant
handling](reaction-participants.md) added 14 tests and five findings.
The combined tree and the two-order simulation both gave
`3be19e3ef45a0e6c9429671dd479d45e9d058f73`. Of 440 heads, 737 pairs
touching common files were checked. The live and offline catalogs
contain 364 drafts including 110 groups, and 163 submissions through
PR 351. The two changes in AromaticityResolver have different review
questions. One corrects a charge, the other addresses repeated use.
The three reaction changes concern separate classes and contracts.

The [distance audit](return-depth.md#distance-differences-within-sectors)
found 14,568 paired pentane frames differing by more than 0.1 Å at
the ends. Both directions of angle substitution reproduced the sign
of the distance change. This remains an exploratory observation.
[File ownership](molfile-streams.md) adds three JUnit tests covering
17 more public targets. The grouped draft retains both reproductions.
All 2,377 portable outcomes matched the combined build. The release
and snapshot checks matched their expected failures. The local service
now rechecks overlapping review heads at submission time.

[Partial configurations](stereo-chains.md#partially-assigned-chains)
through six sites matched 269,451 predicted classes. The same probe
and mapped API were used. The [second grouping](review-groups.md#second-grouping-on-december-29)
preserves the integrated tree and leaves 359 drafts plus 76 open PRs.


The [unassigned-center comparison](odd-chains.md#omitted-middle-configuration)
agreed through seven sites on two JVM runs and RDKit. No new discrepancy
or Java API mapping was needed. [All 451 proposals](review-groups.md#december-29-compatibility-check)
were integrated locally, including the revised but still held molfile-003.
An initial comparison without molfile-003 reported seven changed methods
while the reference build was being regenerated. An isolated rerun with the
same JAR matched every expected outcome. The cause of the first run was
not established. Run candidate checks separately from reference builds.
The first verification rejected the outdated review manifest. Only the
comparator hashes and scope were regenerated. Independent review is pending.

## Current verification

| Measure | Local result |
| --- | --- |
| JUnit on the unchanged pin | 3,425 passed, zero skipped |
| Proposed corrections on the pin | 1,167 expected differences across 897 findings, 836 distinct paired controls passed |
| Combined local proposals | 3,422 passed, [two failed](line-recovery.md). With force-021 outstanding, 3,423 passed and its focused regression reproduced. Origin excluded. |
| Targeted mutations | 194 detected at their required assertions |
| Public methods and constructors | 8,630 of 10,268 entered, 8,247 both explicitly called and entered |
| Dependency groups | 582 of 748 entered, 345 with complete callable overlap, zero signed off |

[Scientific review](release-checks.md), release data, stochastic coverage,
benchmark breadth and untested API behavior remain open. A passing
characterization can preserve an upstream error. Review the
[correction checks](correction-checks.md) separately from ordinary JUnit
results. The [next tasks](#next-eligible-work) follow the historical log.

## Reproduce

Linux x86_64, Python 3.12.3, Git 2.43.0, Maven 3.9.9, JDK 21.0.10,
OpenChemLib 2026.12.1 at 8b796f0e9e24d0e216baf42419806ed62f863ccf.
Use full submodule history for the historical comparison. First setup and
coverage require network access for development dependencies.

```sh
python3 scripts/project.py setup
python3 scripts/project.py verify
python3 scripts/project.py history-java
python3 scripts/project.py ensemble-java
python3 scripts/project.py population-java
python3 scripts/powered.py
python3 scripts/ring_corpus.py
python3 scripts/bridges.py 7
python3 scripts/stereo_chains.py
python3 scripts/odd_chains.py
python3 scripts/unknown_centers.py
python3 scripts/partial_chains.py
python3 scripts/corpus_order.py
python3 scripts/alkanes.py --carbons 18 --trials 10
python3 scripts/project.py coverage-java
python3 scripts/project.py mutation-java
python3 scripts/project.py evidence-java
python3 scripts/project.py benchmark-java
python3 scripts/record_bench.py
python3 scripts/domain_bench.py
python3 scripts/project.py status
```

Run the separate [corpus comparison commands](chains.md) for RDKit and NCI.
The local reports directory contains JUnit results, JaCoCo XML, unentered
signature IDs, historical samples, raw corpus captures and warmed benchmark
samples. Preserve the [replay protocol](state-traces.md) before proposing
any observation changes. The pilot SHA-256 remains
52a924a3e4d9628efab55d9dd83c32e00698761c281a58527cc24d34a9bf3ec8.
The state trace SHA-256 remains
f088eb2d8faf7f28143c64daf645c82d44b239b19ab765da0a7d4e7920d81c7a.

## Results and boundaries

- The [confidence audit](review-calibration.md#confidence-audit-after-pr-299)
  covered 585 findings. After PR 299, 37 of 427 drafts are S3-A.
  Keep molfile-003 blocked. The local review app supports both sort
  priorities and a focused S3-A queue. The audit has no gate effect.

- The [grouped review register](review-groups.md) supersedes the
  initial worksheet. All 109 combined patches passed their focused
  checks. The full integration excluding molfile-003 matched 2,374
  portable outcomes. The app blocks molfile-003 because of PR 280.

- The [December 27 queue analysis](review-calibration.md) separates
  draft volume from severity. It includes a 12-example sample across
  the day and a replay of all 80 initial S3 examples.
  The [hosted 2,348-test run](https://github.com/ManuelSe/ocl-rs/actions/runs/52158674255)
  matched the local evidence for 5f81d44. The [2,365-test run](https://github.com/ManuelSe/ocl-rs/actions/runs/52159606741)
  also matched the archived local results for d62d5b5.

- [Automatic SMARTS](smarts-hydrogen.md) lost minimum hydrogen counts.
  Review smiles-010 and smiles-011 in the same patch. Both fixes
  together pass the new query controls. Four H remains unresolved.
  The [internal severity scale](review-calibration.md#internal-severity)
  orders the original 592 drafts in either direction. Refresh an existing tab.
- [Continuous torsions](return-depth.md#continuous-angles) differed
  in 14,568 pentane pairs despite agreement on the sectors.
- The [draw model](return-depth.md#post-hoc-draw-model) reproduced all
  98,304 streams, including their exhausted positions. Five altered
  models gave different sequences. Independent review found that paired
  pentane angles can differ by up to 48° within the same sector. This
  result cannot establish coordinate or exact torsion equivalence.
  The archive challenges now run under normal verification.
- [Return depth](return-depth.md) passed all 400 development
  comparisons. Independent angle calculations recovered 883,456
  conformers and 99,584 exhausted positions. The stored stream
  replay checks both traversal orders. Two additional mutations
  change the retry limit by one in either direction. The
  [dictionary replay](ccd.md#december-27-replay-through-build-208)
  matched ordered atom and bond data across four captures. Only
  generated layouts varied. The [hosted run for 4800f94](https://github.com/ManuelSe/ocl-rs/actions/runs/52157289944)
  reproduced local evidence for 2,320 tests.
- [SMARTS guessing](smarts-guess.md) produced 72 additional matches
  in 2,880 searches. The proposal removes those differences. The
  [component extraction](component-extraction.md) changes preserve bond
  order and orientation. The fragment proposal changes the no-match
  return from null to an empty list. The earlier clear recursion remains
  relevant on unmodified versions. [Multi-neighbour acceptors](acceptor-sum-gradients.md)
  were tested under all eight subsets of the three acceptor fixes.
  The [candidate check](correction-checks.md) distinguishes the two
  failure sites in the shared branch test.
- [Hydrogen removal](hydrogen-axis-removal.md) now covers both allene
  hands and the case where both surviving bonds already carry wedges
  for adjacent stereocentres. The axis remains unspecified in that case.
  [Connected sets](shredder.md) compare fragment masks with an independent
  enumeration. The Javadoc proposal for indexing changes no bytecode
  when debug information is disabled. [Donor and exit vectors](bond-direction-gradients.md)
  and [terminal acceptors](terminal-acceptor-gradients.md) are checked
  by displacing individual coordinates. The new [mutations](mutations.md)
  challenge charge sharing, fragment size and common substructure scores.
  The [hosted run for d4b00dc](https://github.com/ManuelSe/ocl-rs/actions/runs/52155608538)
  reproduced the local evidence for 2,304 tests.
- [SMARTS ring closures](smarts-closures.md) check predicates at either
  ring number. [Aromatic MMFF torsions](mmff-aromatic-resonance.md)
  revisit the earlier charged five-membered example using equivalent
  localized drawings at fixed geometry. The proposed parameter change
  needs scientific review. The [MCSFast census](fast-mcs.md) separates
  score state, branch search and query copying. See the
  [benchmark integrity controls](domain-benchmarks.md) for the timing
  and oracle checks. The pilot repeated seven timed batches after three
  warmups with the expected benzene identity. No performance inference
  was made during concurrent verification and conformer generation.
- [Explicit aromatic hydrogen](aromatic-hydrogens.md) addresses the
  four earlier reaction failures. [Large stereochemical graphs](large-stereo.md)
  and [cyclic templates](ring-templates.md) check winding and bond
  geometry. A near-linear angle can still prevent E/Z assignment at
  126 atoms. [Font reuse](font-rendering.md) checks first and subsequent
  renders. [Fragment totals](fragment-peaks.md) use an independent
  path census, and [bond selection](bond-selections.md) follows query
  conditions by atom map. [Attached rotations](structure-rotation.md)
  and [torsion relevance](torsion-relevance.md) separate rigid group
  motion from proposal weights. Three additional mutations check
  atom mapping, SVG hit radii and MMFF harmonic signs.
- [Reaction SMILES](reaction-smiles.md) cover allene parsing, parser reuse
  and mapped hydrogen. The four aromatic hydrogen cases need separate
  investigation. [Query markers and SVG](svg-semantics.md) include 100
  nontrivial atom masks. [Hydrazones](mmff-empirical-torsions.md)
  distinguish the reference typing from the Open Babel executable.
  [Large indices](large-ranks.md) were also tested on actual arrays.
  [Row shapes](matrix-shapes.md) include empty rows and partial writes.
  [Release rehearsal](release-checks.md) checks split leakage by input
  bytes and family. The [return audit](return-depth.md) has only synthetic
  evidence at this checkpoint. Hosted CI matched through 0d37569.
- [Isotope-dependent arms](isotopic-arms.md) and [mixed axis files](mixed-axis-files.md)
  extend independent priorities and external record checks. The former
  extends the known cip-003 case and the latter verifies the axial OR
  correction in #195. [Reflected subsets](shape-docking-sets.md) preserve
  coordinates on the combined build. Per-pose flags remain a file format
  limitation. [RXN records](reaction-isotope-files.md) include 1,152
  external records. [Rank statistics](rank-statistics.md) add three
  numerical corrections and three separate mutations now check the rigid
  gradient, quartile selection and divergence. The [return-depth plan](return-depth.md)
  and synthetic controls are separate from the longer development run.
  Hosted CI matched through 8d7923e.
- [CDX parsing](cdxml-import.md) now checks signed binary charges,
  stereo displays, document reuse and positions. Review the hollow wedge
  approximation and generated coordinates separately. [Subsets](subflexophores.md)
  and [visual operations](visual-histogram-operations.md) test parent
  indices, point modes, weights and copied objects. [Rigid overlap](rigid-overlap.md)
  needs the #230 centering change on the older pin. See the dashboard
  for numerical range, divergence and solver checks. The hosted run
  through 48fee16 matched local evidence.
- [MCS mapping](mcs-reaction-mapping.md) keeps input structure and
  automatic label checks together. Among 210 chain reorderings, 74
  duplicate assignments were observed and none remained with the draft.
  Matched manual pairs still need caller review. [Isotope checks](interaction-profiles.md)
  found 60 heavy-atom type differences in 1,812 comparisons. The draft
  removed all 60. The [fragment search](fragment-tree-search.md) checks
  preserve 973 qualifying scores. [Array arithmetic](arithmetic.md)
  includes an opposite-sign scale control that rejected the first
  variance correction. Hosted CI for 6cb89f4 matched local evidence.
- [Native docking refinement](native-refinement.md) now covers the
  minimum over the requested strain references, including a lower fourth
  result. [Floating-point checks](precision.md) distinguish opposite
  infinities and one-sided missing values. Scalar library delegation and
  independent arithmetic anchors are recorded separately.

### Coverage attribution follow-up

The first 2,252-test verification rejected two missing API mappings.
The large-index test now checks the corresponding real int array
overloads directly. The empirical torsion table check reads each
central pair through the public API in addition to parsing the CSVs.
Only the code-source check lacks a mapped API call. No attribution
exception was added. The [hosted 2,209-test run](https://github.com/ManuelSe/ocl-rs/actions/runs/52151377803)
matched the local reports for 0d37569.

The [2,252-test run](https://github.com/ManuelSe/ocl-rs/actions/runs/52154079484)
also passed on the hosted runner. Its downloaded evidence matched the
local results for 755251f.

### Earlier evidence

- The [bridge replay](bridges.md#replay-diagnostics-on-december-27) now records
  bounded mismatch evidence. Full sweeps reproduced all original digests
  for 20,032 and 2,936,384 inputs. The first CI mismatch remains unresolved.
- All [17 approved changes](upstream-review.md#december-27-submission-check)
  were submitted and passed their upstream workflows.

- [Bridged graphs](bridges.md) covered 32 profiles through ten atoms.
  The [MMP](mmp-fragments.md) and [reader](sd-reader.md) panels added
  21 tests. A local build combining proposed changes on 8172df5a passed
  407 portable comparisons. The jar origin check applies only to the pin.
  The [387-test build](https://github.com/ManuelSe/ocl-rs/actions/runs/50901963429)
  matched the local evidence.
- [MMFF vectors](vector-geometry.md) and [docking](docking-engine.md) added
  ten tests. The two new vector discrepancies were the only additional
  differences with proposed expectations on the pin. The combined local
  changes on 8172df5a passed all 417 portable checks.
- The [408-test workflow](https://github.com/ManuelSe/ocl-rs/actions/runs/50904562448)
  matched all nine local reports and three corpus summaries. Dispatch
  results agreed, with a separate run-specific coverage receipt.
- [MMFF fallback tables](mmff-defaults.md) and default docking constructors
  added seven tests. The [bridge corpus](bridges.md) now checks three
  insertion orders and independently counts the input space. All 424
  portable comparisons passed with the combined local corrections.
- [Graph overloads](graph-overloads.md) added five tests and 16 explicit
  signatures. All 429 portable checks passed with the combined proposed
  changes. The 53 domain mutations gave identical reports with one and
  four workers.
- The [418-test build](https://github.com/ManuelSe/ocl-rs/actions/runs/50906104654) matched all nine reports, three corpus summaries and dispatch targets.
  The [stream audit](ring-corpus.md) reproduced all 536,238 full inputs.
  The [benchmark repeat](domain-benchmarks.md) showed timing variation on two workloads.
- [Coordinate decoding](coordinate-decoding.md) added two tests and one finding.
  A local candidate passed 431 portable comparisons. The hosted
  [425-test](https://github.com/ManuelSe/ocl-rs/actions/runs/50906913806) and
  [430-test](https://github.com/ManuelSe/ocl-rs/actions/runs/50907468028) builds
  matched all nine reports, three corpus summaries and dispatch targets.
- [Conformer sets](conformer-set.md) added two tests. The local combined
  corrections passed 433 portable checks. Both new upstream proposals
  are tracked in the review queue.
- The [434-test build](https://github.com/ManuelSe/ocl-rs/actions/runs/50909563787)
  matched nine reports, three corpus summaries and dispatch targets.
  The [boundary review](component-readiness.md) and [rank field check](canonical-audit.md)
  added seven tests. The [release replay](upstream-review.md#release-replay-on-2026-12-26)
  passed all 440 portable checks and the CCD development set.
- [Traversal](traversal.md), [ordered lists](ordered-keys.md) and
  [statistics](statistics-audit.md) added 28 tests, 91 explicit public
  targets and seven regressions. A local build of the seven fixes on
  4a80692d passed all 468 portable tests. The tagged release retained
  precisely those seven failures. Both builds reproduced the 36 pilot
  observations and 52 state traces.
- The [441-test build](https://github.com/ManuelSe/ocl-rs/actions/runs/51995589903)
  and [469-test build](https://github.com/ManuelSe/ocl-rs/actions/runs/51996220039)
  matched all nine reports, three corpus summaries and dispatch targets.
- [Mixed stereo](mixed-stereo-priority.md), [external reactions](reaction-stereo.md)
  and [MMFF](mmff-angle-plane.md) added 21 methods. The nine proposed changes
  together passed 489 [portable comparisons](correction-checks.md), all
  pilot cases and state traces. Serial and parallel execution produced
  identical results for all 58 domain mutations.
- The 2026.12.2 [candidate replay](correction-checks.md) matched all
  489 expected outcomes, including the nine remaining focused failures.
- [MOL queries](mol-query.md) and [nonbonded terms](nonbonded-parameters.md)
  added ten tests. A local build with all eleven proposals on 4a80692d
  passed 499 portable tests. The [exchange panel](mixed-stereo-priority.md)
  reproduced both export paths twice. The [release rehearsal](release-checks.md)
  now rejects a grouped witness eligible only for the wrong behavior.
- The [490-test build](https://github.com/ManuelSe/ocl-rs/actions/runs/51997785248)
  matched the local reports, input order, corpus summaries and dispatch.
  [Substitution](mol-substitution.md) and [docking probes](probe-scoring.md)
  added thirteen tests. All 512 portable comparisons passed with the
  thirteen proposed changes together. Four additional substitution
  witnesses share one underlying finding.
- The [transition study](return-transitions.md) reproduced all 98,304
  return slots with four and six workers. All 56 paired effects passed
  the development bounds. The [mixed stereo exchange](mixed-stereo-priority.md)
  covered 256 identities and two export routes.
- The [513-test build](https://github.com/ManuelSe/ocl-rs/actions/runs/51999273943)
  matched all nine reports, three corpus summaries, input order and dispatch targets.
- [Thirteen new proposals](upstream-review.md#december-26-local-proposals)
  are staged for review. All examples were executed on five builds each.
  Both CCD runs on the combined candidate passed. The full input-order
  audit reproduced 488,250 rings and 47,988 stereo records. The labelling
  audit reproduced 315 profiles across 1,528,776 carbon skeletons.
- [Radius lookups and integer keys](radius-keys.md) added three methods.
  The radii-001 proposal is documentation only. The compiled class
  remained byte-identical. The combined build passed all 515 portable
  methods. Both 2026.12.2 and 4a80692d matched the required 17 failures
  and 498 passes. The [independent comparison](radius-keys.md#independent-radius-check)
  now verifies both wheel hashes and repeats the getter sweep. Six
  manual negative controls were rejected. All four [CCD pairings](ccd.md#december-26-cross-build-comparison)
  differed only in generated planar positions.
  The 18-JVM domain benchmark finished with
  all workload checks passing. Treat the timings as provisional because
  other work was running on the machine.
- The [516-test build](https://github.com/ManuelSe/ocl-rs/actions/runs/52000102392)
  matched nine reports, three corpus summaries, input order and dispatch targets.
- [Flexophore storage](flexophore-index.md) covers 20,825 point pairs and
  the empty copy regression. All fourteen behavioral proposals together
  passed 518 portable tests. Both 2026.12.2 and 4a80692d matched the
  expected 18 failures and 500 passes. The local review app includes a
  separate documentation proposal for the radius table. Both combined
  [CCD replays](ccd.md) passed on the development partition.
- The [radius replay build](https://github.com/ManuelSe/ocl-rs/actions/runs/52000827757)
  matched all nine reports, three corpus summaries, input order and dispatch targets.
- [Cluster membership](flexophore-clusters.md) was checked on five builds.
  The initial combined build passed 522 portable checks. The release and
  upstream snapshot each matched 19 required failures and 503 passes.
  The review app includes fifteen behavioral and two documentation drafts
  from this session. The larger graph sweep remains a development check.
- The [519-test build](https://github.com/ManuelSe/ocl-rs/actions/runs/52001585052)
  matched nine reports, three corpus summaries, input order and dispatch targets.
- The [downstream check](flexophore-clusters.md#flexophore-004-and-the-combined-proposal)
  uncovered a second failure during interaction aggregation. The revised
  proposal covers both problems, with 5,418 completed summaries and
  524 passing portable methods across the combined build. The release
  and snapshot each matched 20 required failures and 504 passes.
  Interaction lists can change when a new group is included. Both
  [CCD runs](ccd.md) on the revised candidate parsed 41,857 inputs.
  Differences were confined to generated planar positions.
- The [523-test build](https://github.com/ManuelSe/ocl-rs/actions/runs/52002247617)
  matched all nine reports, three corpus summaries, input order and dispatch targets.
- [Benchmark repeats](domain-benchmarks.md#development-repeat-on-2026-12-26)
  checked 54 JVMs after the storage work. Output digests matched in every
  run. Seven corrupted reports were rejected. Timing variation persisted
  with fixed CPU affinity. GitHub confirmed merges for #272 and #273,
  correcting two closed labels in the review table. Both standalone
  [flexophore probes](flexophore-clusters.md#reversed-expectations) rejected
  reversed expectations in both directions.
- The [525-test build](https://github.com/ManuelSe/ocl-rs/actions/runs/52003016135)
  matched nine reports, three corpus summaries, input order and dispatch targets.
  All 116,738 [source-line records](scope.md#full-jacoco-comparison-on-december-26)
  matched. The earlier 523-test run differed in 250 lines.
- The [profile 123 rerun](https://github.com/ManuelSe/ocl-rs/actions/runs/52003990487)
  and [separated bridge output](https://github.com/ManuelSe/ocl-rs/actions/runs/52091259630)
  both passed. The downloaded reports and all three corpus summaries matched
  local measurements. The original unretained mismatch remains unexplained.
- [Search](search-execution.md), [stereo enumeration](stereo-enumeration.md),
  [stationary starts](mmff-initial-minimum.md) and [nonbonded pairs](mmff-nonbonded-cutoffs.md)
  added 25 methods. Both search engines returned four hits for one slot in a
  synchronized probe. The isolated and combined fixes each returned one.
  All ten proposals were staged for review. The 549 portable checks passed
  on the combined build.
- [Little-endian streams](little-endian-streams.md), [DoubleVec](doublevec.md)
  and [angle operations](util-angle.md) add 29 methods. Eight isolated
  proposals passed their controls. The combined replay passed all 578
  portable checks. The review app displayed all 121 entries in live and
  offline mode. No local approval was simulated against the live queue.
- [Hosted verification of dfb64c3](https://github.com/ManuelSe/ocl-rs/actions/runs/52092809346)
  matched nine reports, three corpus summaries, input order and dispatch.
- [IDCode fields](idcode-parser.md), [ring features](ring-features.md)
  and [bond lengths](bond-length-set.md) add 26 methods. The first run
  exposed two unmapped reflective tests. Direct comparisons now bind
  both to the public lookup. The combined replay passed 604 portable
  checks. Eight behavior proposals and one documentation change were
  staged. [Six new mutants](mutations.md#december-27-controls) cover
  aromaticity, enantiomer reduction, uncertainty, norms, angles and bytes.
- [Hosted verification of 1bdc22f](https://github.com/ManuelSe/ocl-rs/actions/runs/52093426786)
  matched local reports, all three corpus summaries, input order and dispatch.
- The first integrated geometry check ran before its evidence page was
  present. The complete rerun passed after all 139 evidence links and
  paired test mappings were checked.
- [Indexed matches](indexed-search.md), [charge assignment](mmff-charge-assignment.md)
  and [geometry](molecule-geometry.md) add 33 methods. The combined
  build passed 637 portable checks. The charge allocation remains
  provisional. Free azide and nitrile oxide remain outside its scope.
- At 5f013d1, all 657 tests passed and 70 mutants were killed. The 19 new methods
  cover [canonical stereo and tautomer modes](canonizer-util.md) and
  [oxidation states](oxidation-states.md). Both comparison builds reproduced
  all 60 outstanding failures. The combined proposal passed 656 portable
  methods. A varying sulfur failure site was stabilized by sorting fixture
  labels. No observation was replaced. The tautomer proposal still needs
  review of one-way transfers. Five new drafts await approval.
- Hosted runs 52094729906 and 52095493635 for 8ad89e6 and 6cea176 matched
  local evidence including order, dispatch and the three corpus summaries.
- Hosted run 52098074692 for 993d54b matched local reports, order, dispatch
  and three corpus summaries.
- At 993d54b, all 723 tests passed on the pin. The 66 additions cover
  [editing](atom-edits.md), [atom functions](atom-functions.md),
  [3D properties and distances](molecule3d.md),
  [canonical stereo](canonizer-api.md), [hydrogen geometry](hydrogen-assembly.md)
  and additional [valence controls](graph.md) for merged PR 189.
  Both comparison builds retained all 84 required failures. The combined
  fixes passed all 722 portable methods. A first coverage attempt reached
  the recursive clear exception before any completed extraction line.
  Separate distance and component controls closed this measurement gap.
  Relative stereo still has 448 unresolved cases. Review 24 new drafts.
- Hosted run 52096369181 for 5f013d1 matched local evidence, including
  three corpus summaries, execution order and dispatch counts.
- [Graph editing](graph-edits.md), [wedge projections](wedge-projections.md),
  [relative group merging](graph-esr-merge.md), [stereo helpers](stereo-edit.md)
  and [substituent lookup](named-groups.md) add 29 methods. The pin reproduced
  180 focused discrepancies and thirteen related outcomes. Both comparison
  builds matched the 94 required failures. The combined candidate passed 751
  portable methods. Ten new drafts await review. Crossing metal edges were
  already covered by PR 290. No duplicate draft was added. Review the proposed
  exception on exceeding 32 ESR groups and the extra copy on parity lookup.
- At 0c022da, all 752 tests passed. The next 33 additions cover
  [PDB assembly](pdb-assembly.md), [hydrogen copy maps](graph-hydrogen-maps.md),
  [tautomer state](tautomer-state.md) and [arrays](array-utilities.md).
  The comparison builds each reproduced 107 required failures. All 784
  portable methods passed together on the proposed fixes. Thirteen drafts
  are pending review. Metal collision checks cover Java charge heuristics
  only. The all-empty nested array policy also needs review.
- Hosted runs [52098950488](https://github.com/ManuelSe/ocl-rs/actions/runs/52098950488)
  and [52099685134](https://github.com/ManuelSe/ocl-rs/actions/runs/52099685134)
  matched local results for 0c022da and 790a69d, including order,
  dispatch and corpus checks.
- The next 48 tests cover [PDB metadata](pdb-entry.md), [functional group
  similarity](functional-hierarchy.md), [rotations](bond-rotation.md) and
  [MMFF input order](mmff-inputs.md). Fifteen more drafts await review.
  The release and snapshot each produced 122 required failures. The
  cumulative candidate passed all 832 portable checks. Review the effect
  on similarity scores and atom index handling before approval.
- At b4029d9 the [hosted run](https://github.com/ManuelSe/ocl-rs/actions/runs/52101460254)
  matched local reports, order, dispatch and corpus summaries.
- The next 45 methods cover [mmCIF](mmcif-entry.md), [optimization](optimization-boundaries.md),
  [drawing](drawing-objects.md) and [classification](reaction-classification.md).
  Eighteen drafts were added. The unchanged release and snapshot each
  reproduced 140 required failures. All 877 portable checks passed on the
  cumulative snapshot. Review the mapping bound and old arrow stream
  fallback. The descriptor-leak check uses Linux facilities.
- Hosted [8fbefa0](https://github.com/ManuelSe/ocl-rs/actions/runs/52103080948)
  reproduced tests, dispatch, order, mutations, call coverage and corpus
  results. Interface coverage was eight lines and three branches lower.
  Removing xrdb from the path for DrawingObjectTest reproduced the exact
  change in HiDPIHelper.getUIScaleFactor. All eleven cases also passed with
  a fixed scale.
- The next 79 cases add [DWAR](dwar-entry.md), [binary](binary-codec.md),
  [reaction indexing](reaction-index.md), [transformations](transformations.md),
  [depiction](depictor-views.md), [restraints](harmonic-restraints.md),
  [strain](empirical-strain.md) and [file and parameter searches](mmff-file-search.md).
  Thirty-two drafts await review. Both comparison builds reproduced 172
  required failures and the cumulative candidate passed all 956 portable
  tests. The first match filter missed reordered products. A revised filter
  retained every match in the 2,592-case sweep. Review the proposed search
  callback and binary representation of reaction counts above nine.
- At b76ae2e all 957 tests passed with 88 targeted changes detected.
  The following 58 methods cover [Markush groups](markush-enumeration.md),
  [MOL2](mol2-entry.md), [reaction state](reaction-state.md),
  [RF geometry](rf-geometry.md), [rotations](rotation-vectors.md)
  and [MMFF angles](mmff-molecular-lookups.md). The release and snapshot
  each reproduced 193 required failures. The combined candidate passed all
  1,014 portable tests. Of 22 additional pinned differences, 21 have new
  drafts and co2-001 is covered by upstream PR 186. Review the proposed
  charset, layout and mapping policies. Axial Markush stereo remains open.
- Hosted validation on 741ab5f matched local scope including the drawing
  paths, challenge, mutations, dispatch and bridge results. Fresh local
  captures of 19,500 rings and 1,332 stereo inputs matched hosted order
  and summaries exactly after refreshing the common.py provenance. The
  differential job failed in Maven setup and was retried separately.
  Both jobs passed with caching enabled on 6d48d84. Hosted inputs,
  coverage, mutation results, failure sites and corpus order matched.
- At 741ab5f all 1,015 tests passed locally. Hosted b76ae2e matched
  local evidence except the previously isolated display path (eight
  lines and three branches). The next 29 checks cover [fingerprints](fingerprint-tree.md),
  [RF scoring](rf-density.md) and [projections](stereo-bond-projections.md).
  All eleven proposals are in local review. Both unchanged comparisons
  reproduced 204 required failures. All 1,043 portable checks passed on
  the combined build. A method parameter prevented initial discovery in
  the comparison runner. JUnit now injects the directory into a field.
  Paired horizontal Fischer projections remain limited by shared bonds.
- The hosted differential retry on 741ab5f passed without a code change.
  At 6d48d84 local verification passed all 1,044 tests and 88 targeted
  mutations. The next 48 tests cover [common substructures](common-substructure.md),
  [fragment lists](fragment-lists.md), [pharmacophore vectors](pharmacophore-vectors.md),
  [pose terms](docking-pose-terms.md) and [flexible derivatives](flexible-geometry.md).
  The release and snapshot each reproduced 225 required failures and
  all 1,091 portable methods passed with the combined corrections.
  Review the 21 proposals locally. In particular check the new point
  discriminator, changed center ownership, related orientation patches
  and the two isolated trajectory differences before approval.
- The next 30 tests after f81154c cover [fragment alternatives](mcs-candidate-growth.md),
  [reaction queries](subreaction.md) and [integer buffers](integer-buffer.md).
  Nine additional differences affect the pin, including one branch
  pruning issue with two distinct failure sites. The release and snapshot
  each reproduced 236 required failures. All 1,121 portable tests passed
  on the combined build. The tenth draft, srsearch-004, reproduces only
  on those newer builds. It is tracked separately from the pin. No
  automatic exception is made for any other candidate revision.
- Hosted f81154c matched local coverage, mutations, failures, dispatch
  and corpus order. At 96b7f3d local verification passed 1,122 tests.
  The following 39 tests cover [connected fragments](fragment-generators.md),
  [mask storage](fragment-bit-array.md), [torsion strategies](generator-state.md)
  and [reaction rows](reaction-rows.md). Fourteen drafts await review.
  Both unchanged comparisons reproduced 251 specific failures. The
  cumulative snapshot passed 1,160 portable checks. Rebuild stored
  stereo-free reaction keys if adopting rxsearch-002. Six adaptive
  searches changed at 60° sampling. The 96 standard cases retained
  their ordered results. The [warmed benchmark](domain-benchmarks.md)
  passed its output checks but all three domains flagged timing variation.
  Nine new source mutations brought the total to 97.
- Hosted 96b7f3d matched local coverage, challenge, dispatch, mutations
  and corpus order. At 38310a0 all 1,161 tests and 97 source mutation
  checks passed locally. The following 22 tests cover [SD streams](sd-writer.md),
  [allene groups](reaction-allenes.md) and [rigid fragment caches](rigid-fragment-state.md).
  The release and snapshot reproduced 259 required failures each.
  The combined build passed 1,182 portable methods. Six drafts are in
  local review. Existing caches would need regeneration for corrected
  likelihoods. A failed parallel export would now notify the caller.
- Hosted 38310a0 reproduced local signatures, coverage, challenge, order,
  mutations and dispatch. The [generic reaction panel](reactor.md) adds
  17 tests. Five behavioral proposals and one documentation edit are
  staged for review. Both comparison builds reproduced the 264 required
  failures. The corrected snapshot passed all 1,199 portable checks.
  [Record benchmarks](record-benchmarks.md) passed output checks across
  36 JVMs. Timing variation persisted under restricted CPU affinity.
- Hosted 10d5335 matched local API, coverage, dispatch, challenge,
  mutation and corpus results. Eleven more tests check [reaction mapping](mapping-readiness.md)
  and [racemate handling](racemate-state.md). Both comparison builds
  reproduced 267 differences. The cumulative candidate passed 1,210
  portable checks. Two new proposals are in local review. Repeated
  conversion has a second regression linked to the same change.
- Hosted 6e0efef matched local coverage, challenge, order, mutation
  and dispatch results. Another 23 tests cover [subgraphs](subgraphs.md),
  [distance bins](distance-bins.md) and [fragment geometry](fragment-geometry.md).
  The comparison builds each reproduced 275 required failures. All 1,233
  portable checks passed on the cumulative candidate. Eight proposals
  are in local review. Keep existing descriptor and conformer outputs
  separate from these proposed corrections.
- Hosted 41eb805 agreed on calls, entries, dispatch, cases, mutations,
  challenge and corpus order. Its interface branch count was 79 versus
  81 locally. The next local run returned to 79. The earlier local XML
  was overwritten. Investigate worker timing in FileHelper before
  attributing the historical difference.
- The [release rehearsal](release-checks.md) rejected 72 report swaps.
  Another 39 tests cover [relative axes](mixed-axis-identity.md),
  [node storage](point-node.md) and [conformer rules](self-organization.md).
  The release and snapshot reproduced 293 required failures each. All
  1,272 portable checks passed with the twelve proposals applied.
  The proposed axis change preserves the existing tied-axis limitation.
- Hosted 07af3ba matched all checked reports. [File lookup timing](file-helper-coverage.md)
  reproduced the two-branch variation in a controlled comparison. New
  controls include a pending lookup and timeout. The parameterless
  method selectors now use JUnit temporary-directory fields.
- Another 82 tests exercise [matrix](matrix-storage.md) and [statistical](matrix-statistics.md)
  operations, [graph selections](extended-graph-functions.md), [group counts](extended-group-functions.md),
  [distance rules](distance-rules.md), [file handling](compound-files.md),
  [drawing geometry](generic-geometry.md) and [interaction types](interaction-statistics.md).
  All 1,354 portable checks passed on the combined candidate. The release
  and snapshot reproduced 322 required failures each. The 29 new
  proposals remain pending review.
- Hosted fb65d7d matched the retained evidence including the branch
  counts. Run `python3 scripts/project.py status` for current public
  coverage. The summary is suppressed if the underlying maps differ.
- Added 67 checks for [spline fits](spline-boundaries.md), [word
  operations](int-words.md), [score definitions](int-scores.md),
  [array calculations](array-calculations.md) and [molecule editing](graph-construction.md).
  The combined candidate passed 1,421 portable checks. The release
  and snapshot each reproduced 350 expected failures. The 28 new
  proposals are available for review.
- [Hosted 89764df](https://github.com/ManuelSe/ocl-rs/actions/runs/52115935526)
  matched the retained local reports, test order and branch counts.
- Added 33 checks for [MMFF restraint behavior](mmff-constraint-geometry.md),
  [query valence](atom-list-valence.md) and [array conversion](array-text.md).
  The combined candidate passed 1,454 portable checks. The release
  and snapshot each reproduced 361 expected failures. Two of those
  checks cover additional consequences of moledit-004. Nine new
  proposals were prepared for review.
- [Hosted 2a27ae4](https://github.com/ManuelSe/ocl-rs/actions/runs/52117055392)
  and [76216dd](https://github.com/ManuelSe/ocl-rs/actions/runs/52117962396)
  matched the retained local reports, test order and branch counts.
- Added 32 tests covering [SAR scaffold grouping](scaffold-partition.md),
  [packed byte operations](byte-vector.md) and [docking alignment](docking-reference.md).
  The combined candidate passed 1,486 portable checks. The release
  and snapshot each reproduced 373 expected failures. Two additional
  failures are covered under sar-001. Ten new proposals await review.
  The original comparison timed out at 120 seconds. A stack sample
  showed the same ray loop as the existing docking checks. Moving
  the new class to that JVM group resolved the timeout without
  changing the cases or deadline.
- Thirty-two new tests cover [RDfile and RXN records](rd-isotopes.md),
  [generated torsion indices](conformer-index.md), [metal geometry](metal-coordination.md)
  and [strain reporting](docking-strain.md). Ten proposals are available
  for review. The candidate passed 1,518 portable checks. Each unchanged
  comparison build produced 390 required failures including seven
  additional observations linked to three of the new findings.
- The [release rehearsal](release-checks.md) now recomputes class
  coverage and unique mutation kills from a synthetic reviewed scope.
  All 18 tests passed, including rejection of incomplete reports,
  incorrect totals and wrongly attributed detections.
- [Histogram checks](histogram.md) isolated seven discrepancies. All
  1,529 portable checks passed together on the proposed changes.
  Each unchanged comparison build showed 397 required failures.
- [Paired torsions](two-rotors.md) and [docking moves](docking-moves.md)
  reproduced across worker counts. All 54 and 36 planned comparisons
  passed. The verification command checks the stored summaries. Use
  the separate capture commands to repeat the sampling.
- Seventy-five new tests cover [structure geometry](structure-calculator.md),
  [extended operations](extended-selection.md), [flexophore graphs](histogram-graphs.md)
  and [statistics](summary-statistics.md). All 1,604 portable checks passed
  with the changes combined. The unchanged tag and snapshot each required
  425 failures. Five of the additional observations share a root cause
  with another test, including the previously reported DoubleArray append.
  Twenty-three drafts were added to the local review app.
- The [hosted reaction and geometry run](https://github.com/ManuelSe/ocl-rs/actions/runs/52120451251)
  passed and matched local evidence at 0622d76.
- Twenty-nine new tests exercise [spatial cuts](structure-selection.md),
  [visualization round trips](visual-codec.md) and [matrix operations](matrix-transforms.md).
  Ten new drafts were checked separately and together. All 1,633 portable
  checks passed on the combined candidate. The two unchanged comparison
  builds each showed 435 required failures. A file test initially failed
  discovery in the named-method runner. A JUnit temporary directory field
  retained automatic cleanup and restored zero-argument selection.
- The [hosted histogram run](https://github.com/ManuelSe/ocl-rs/actions/runs/52121522356)
  matched local evidence at 27b9058.
- The [stereochemical cycle comparison](stereo-rings.md) reproduced
  242,736 records twice through seven sites. Both Java and RDKit matched
  17,820 predicted classes. The molecule-level label discrepancy on
  mirror-invariant rings remains open. [Stretch-bend checks](mmff-stretch-bend.md)
  covered 277 explicit rows and all twelve classes. All six focused
  mutations were detected outside the routine mutation suite.
- Hosted results matched local evidence for the
  [graph checkpoint](https://github.com/ManuelSe/ocl-rs/actions/runs/52122422851)
  at 3cd5cf7 and [spatial descriptor checkpoint](https://github.com/ManuelSe/ocl-rs/actions/runs/52123248194)
  at dc3d312.
- [WMF depiction](wmf-export.md) and [flexophore matching](flex-matching.md)
  added 55 tests and 15 drafts. The combined candidate passed all 1,692
  portable checks. Each unchanged comparison build produced 456 required
  failures. The [ring comparison](stereo-rings.md) also covers absolute
  group and center flags through seven sites, with a literal closure
  example to check the tag convention independently of the generator.
- [Mapping](reaction-mapping.md), [assignment equality](graph-assignments.md)
  and [ring inversion](inversion-rings.md) added 19 tests and eight drafts.
  The combined candidate passed 1,711 portable checks. Both unchanged
  comparison builds produced 465 required failures. The local eight-site
  [ring study](stereo-rings.md) reproduced the predicted 103,476 classes.
  Hosted validation passed through 79fb8a0.
- [Mutation](mutator.md), [stereo diagnostics](mutator-stereo.md),
  [scaffolds](scaffold-selection.md), [substructure traversal](tree-walk.md)
  and [torsion variants](mmff-torsion-variants.md) added 62 tests and
  14 drafts. The combined candidate passed 1,773 portable checks.
  Both comparison builds produced the required 488 failures.
  Hosted validation passed through 03422e4. The coverage run initially
  stopped because MutationBiasProvider has no lines of executable code.
  Its callback behavior is tested through MutatorTest.
- [Matrix helpers](matrix-functions.md), [static plane parameters](mmff-static-plane.md)
  and [torsion scores](torsion-potential-grid.md) added 22 tests and eight
  drafts. All 1,795 portable checks passed on the combined candidate.
  Both unchanged comparisons required 500 failures. The independent
  [odd-chain comparison](odd-chains.md) matched 143,967 identities and
  rejected 18 negative controls. Hosted validation passed through 6348976.
- [Exit geometry](exit-geometry.md), [main-group stereo](main-group-stereo.md),
  [CIP with explicit hydrogen](explicit-hydrogen-cip.md) and [descriptor
  visibility](hidden-points.md) added 43 tests and 11 drafts. The combined
  candidate passed 1,838 portable checks. Each comparison build required
  520 failures including four checks of cip-003 that pass on the pin.
  Six more targeted source mutations were detected. Hosted validation
  passed through 897fddb.
- [Pharmacophore trees](tree-descriptors.md) and [volume spheres](volume-gaussians.md)
  added 31 tests and 15 local drafts. All 1,869 portable checks passed
  on the combined candidate. Each unchanged comparison build produced
  the required 535 failures. Review ptree-011 before ptree-002 because
  the latter exposes 76 additional zero-score cases. Hosted validation
  passed through 9475a79, including the odd-chain replay.
- [Dative stereo](dative-stereo.md) and [matched pairs](mmp-services.md)
  added 24 tests and eight drafts. Review both parser changes before
  dative-003. The writer alone can lose coordinated phosphorus stereo.
  All 1,893 portable checks passed together. Both unchanged comparison
  builds reproduced the required 548 failures. [CCD replay](ccd.md)
  found differences only in generated planar coordinates.
- The [aromatic proposal](aromatic-smiles.md) eliminated 1,053 rewrite
  differences but changed 1,189 initial strings. All 1,902 portable checks
  passed with the combined proposals. Both comparison builds gave the 554
  required failures. Preserving the length of the corrected naphthalene
  check retained the earlier failure locations. No pin observations changed.
  [Release checks](release-checks.md) now distinguish a characterized
  exception from agreement and check both CI and replay contents.
- [Synthon assembly](synthon-assembly.md), [triangle matching](pharmacophore-triangles.md),
  [hydrogen identity](diastereotopic-atoms.md) and [binary fingerprints](binary-skeleton.md)
  added 37 tests, ten drafts and five targeted mutations. The combined
  candidate passed all 1,939 portable checks. Both comparison builds
  reproduced 567 failures. A strict cap in pptriangle-004 can remove
  an exact match. The [rehearsal](release-checks.md) rejected all 72
  substitutions of inner evidence. Hosted validation passed through f3769af.
- [CDX](cdx-export.md), [HOSE codes](hose-code.md), [shape optimisation](shape-optimizer.md),
  [grid geometry](geometry-and-grid.md) and [clustering](matrix-functions.md)
  added 43 tests and ten drafts. All 1,982 portable checks passed with
  the combined proposals. Both comparison builds reproduced the 581
  required failures. [Access paths](scope.md) retain every public member.
  Hosted validation passed through 3352e86. Two runs differed by one
  convergence branch, addressed by a second one-cluster fixture.
- [CDX bond orders](cdx-orders.md), [descriptor routing](descriptor-routing.md)
  and [PheSA poses](shape-poses.md) added 21 tests and seven drafts.
  All 2,003 portable checks passed together. The unchanged release and
  snapshot each reproduced 588 failures. The [composition audit](ccd.md)
  found 282 reserved families shared with other development data. The
  split is unchanged. The three [new mutations](mutations.md) test CDX
  input, output and the rotation direction. Hosted CI passed through
  f7c4726. The same one-branch clustering variation was present there.
- [Build 165](ccd.md) preserved the ordered atom and bond data across
  41,857 development records. The [review queue](upstream-review.md)
  reconciles all 601 findings with submissions and draft proposals.
- [Carbonyl derivatives](acceptor-gradient.md) added four methods. The
  unchanged release and snapshot each reproduced 590 failures. The
  combined proposals passed all 2,007 portable checks. The Cartesian
  correction is awaiting review. No active optimizer caller was found.
  Hosted checks passed through ae311bd, including the clustering controls.
- [Signature analysis](scope.md#parameter-and-result-types) checked
  10,268 descriptors and added four tests. The original package filter
  omitted three regression tree calls. The [JAR-based index](inventory-audit.md)
  recovered all three without losing any existing call. Combined fixes
  passed 2,011 portable checks. Both unchanged comparisons reproduced
  590 failures. Hosted artifacts matched through 63b71ab.
- The exploratory [two-rotor replay](two-rotors.md) found identical
  sequences across compounds sharing each seed. The [docking replay](docking-moves.md)
  checked all 28 pair distances per pose and rejected a mirror image by
  signed volume. Both checks use retained development captures.
- The Java suite now includes the [linear SVR cases](linear-svr.md),
  two-feature classification, connected ring pairs and identity mode
  lookup. Three more [targeted mutations](mutations.md) were caught.
  The release rehearsal now includes the field edits in normal verify.
  The two earlier hosted runs through cb02985 matched local artifacts.
  The unmodified comparison builds reproduced 590 expected failures.
- The [linear SVR probe](linear-svr.md) passed on all four builds and
  the mapper resolved 14 targets in org.machinelearning. This is a
  standalone check outside the 2,012-test measurement.
- The [field-level rehearsal](release-checks.md#field-level-rehearsal)
  rejected 2,328 of 2,331 synthetic edits. Three omissions retained
  consistent claims. Review the negative control's call evidence before
  using any production packet.
- The [graph and identity fixture](graph-identity-gaps.md) reached 11 of
  16 remaining entries in a separate JVM. The other five had no METHOD
  counter. No supplemental hits were added to official totals.
- The [bridge formula check](bridges.md#formula-counts-by-bridge-profile)
  agreed in all 5,168 occupied bins. The replay used the original 32
  profile captures and verified hydrogen balance on every record.
- [Traversal maps](traversal-maps.md) checked 103,476 ring identities
  and 143,967 odd-chain identities. Nine damaged controls failed. The
  two executable replays use the local seven- and eight-site captures.
  No IDCode or accepted observation changed.
- Corrected repeated ArrayUtilsCalc entries in the dashboard and qualified
  ambiguous class names. All 353 rows matched the class coverage report
  individually, including both line and branch counts.
- 3425 JUnit methods passed, zero skipped. Two fresh captures reproduced
  36 pilot cases, 52 state sequences and 78 frames. The independent checks
  include 110 field assertions and 29 identity relations. 120 [targeted](mutations.md)
  mutants were caught.
- [Ensemble replay](ensembles.md) produced 400 frames twice across 104
  streams. A separate screen checked 4,096 first torsion proposals.
  [Charge checks](parameters.md) covered 9,900 MMFF94 keys in both directions.
  [RDKit comparison](../reports/charges.json) agreed on types, formal and
  partial charges at 72 atom indices across eight inputs.
- [Axial OR loss](axial.md) and [incomplete RXN acceptance](reaction-files.md)
  reproduced on the pin and 9cb9923f. PRs 188–196 are now merged upstream.
- Eleven further findings have paired controls in [MOL I/O](io-audit.md),
  [reaction processing](reaction-audit.md), [MMFF and PheSA](model-audit.md)
  and [matrix calculations](matrix-audit.md). All 22 audit tests reproduced
  on both 8b796f0e and 9cb9923f. PRs 197–204 have merged upstream.
  All 86 submitted PRs through #273 were merged as of December 26.
  Refresh the watcher before any new upstream comparison.
  On 8172df5a the [comparison replay](upstream-review.md#upstream-replay-on-2026-12-21)
  passed 349 portable tests with separate expectations for merged changes.
  All 897 discrepancies remain pending disposition on the unchanged pin.
- Twenty tests cover [assignment](assignment-panel.md), [ionization](ionization-panel.md),
  [catalyst stereo](catalyst-stereo.md) and [3D field boundaries](reaction-3d.md).
  Five isolated fixes passed their controls and the combined replay.
  At [0e8e0d0](https://github.com/ManuelSe/ocl-rs/actions/runs/50895671816)
  eight reports and both corpus summaries matched local output byte for byte.
- [Docking gradients](dock-ranking.md), [torsion energy](torsion-parameters.md),
  [pseudoasymmetry](pseudo-stereo.md) and [repeated groups](mirror-balance.md)
  add 24 methods. With [proposed expectations](correction-checks.md) there
  were 82 expected differences on the pin. All 373 portable methods passed
  on a local comparison build combining proposed changes. The
  [f04aa71 workflow](https://github.com/ManuelSe/ocl-rs/actions/runs/50897150357)
  reproduced eight reports and two corpus summaries byte for byte.
- [Conformer APIs](conformer-api.md) and [double-bond ranking](molfile-parity.md)
  added 13 methods. The expanded alternative run has 86 expected
  differences on the pin. All 386 portable checks passed on a local
  combined build. The [CCD comparison](ccd.md) read 41,856 of 41,857
  inputs twice on the pin and all 41,857 after repair. It reserved 10,569.
  Both [8546d85](https://github.com/ManuelSe/ocl-rs/actions/runs/50899576100)
  and [3ac3de8](https://github.com/ManuelSe/ocl-rs/actions/runs/50900541241)
  passed hosted validation.
- [Canonical rank packing](canonical-audit.md) loses wide field bits in
  496 of 3,969 width pairs. Exchanging two query fragments split one
  IDCode at 2,048 atoms. The corrected class passed the sweep and
  326 portable tests on the combined comparison build.
  The same error was confirmed with eight helper settings and separately
  on a four-neighbor query at 8,192 atoms.
- [Paired conformer protocol](powered.md) prespecifies 8,192 seed blocks.
  Both passes matched on 32,768 first returns. All twelve intervals
  fell inside the specified margins. Thirteen corrupt controls failed.
- [Minimizer state](force-field-events.md) covers both outcomes of the
  notification timer, interrupted state and four local challenges.
  The combined comparison passed all 329 portable tests and reproduced
  all 36 pilot cases and 52 state sequences.
- [Electrostatics](electrostatics.md) checks 108 raw derivatives and 11
  pair-selection graphs. The [MMFF scaling check](scale-gradient-audit.md)
  isolates force-003. The comparison build passed all 324 portable tests.
- [Descriptor initialization](publication-audit.md), [lookup checks](lookup-panel.md)
  and [headless drawing](draw-panel.md) add 12 methods. The submitted
  changes through PR 245 passed 315 portable methods with matching expectations.
- [Transformation sequences](transform-panel.md) and [bit vectors](bitvector-panel.md)
  add five findings. The [combined replay](upstream-review.md#transformation-and-bit-vector-replays)
  passed all 303 portable tests with corrected expectations.
- [Ring topology](ring-panel.md) covers 968 builds. [Cartesian tests](coordinates.md)
  cover all 52 declared callables. The [MMFF panel](mmff-panel.md) includes
  9,900 bond keys and 18 directed water pairs. All 286 portable tests passed
  together with the submitted patches through PR 239 and corrected assertions.
- [Catalyst tests](catalysts.md) cover 256 encoder combinations, separate
  byte and string fields and mutations of copied lists.
- [SMARTS](smiles-audit.md), [descriptors](descriptor-audit.md), [docking](interaction-audit.md),
  [PDB](pdb-audit.md), [alignment](alignment-audit.md) and [prediction](prediction-audit.md)
  cover 18 further discrepancies.
- [Substructure](substructure-audit.md), [CIP](cip-audit.md),
  [standardization](standardization-audit.md), [shape alignment](shape-alignment-audit.md)
  and [returned conformers](population-audit.md) added 46 tests, 11 findings
  and one documentation correction. The separate replay reproduced 2,186
  frames and 1,024 first returns twice and rejected 13 damaged streams.
  [Atom types](atom-type-audit.md) and [flexible optimization](flexible-search-audit.md)
  add 14 tests and three further findings. All 21,576 table rows were checked.
- [Linear algebra](linear-algebra-audit.md) and [formulas](formula-audit.md)
  add three findings. [Batch tests](batch-audit.md) exercise 19 inputs
  under 24 schedules and check timeouts and retries.
  [Alkane identities](alkanes.md) agreed across 1,528,776 trees through C21.
  Two JVMs reproduced all IDs. Independent counting matched 315 degree profiles.
  The smaller C18 study uses ten builds per tree.
- All 267 portable methods, 52 traces and 36 pilot responses passed on
  ec326832, 56afe699, 45b1a43f and a local build with proposed patches for the first 55 findings.
  Each build used the corresponding assertions. See the
  [queue](upstream-review.md) for expectations and current status.
- [Domain benchmarks](domain-benchmarks.md) ran across 18 JVMs. All
  expected outputs matched. All three workloads triggered a spread or
  drift warning locally. Do not infer a stable speedup.
- The [run record](run-evidence.md) rechecks the [area totals](scope.md)
  against the raw XML. Linux project commands now serialize access to
  the shared Maven target. Regenerate inventory before coverage.
- [Issue 183](numerical.md) reproduced before minimization with the historical
  parent and merge, two JVM runs each. Numerical screens remain provisional.
- [Stereo chains](stereo-chains.md) matched all 24,123 predicted classes
  in Java and RDKit. The mirror test found exactly 129 meso classes.
  All 143,964 explicit hydrogen variants matched their predicted identities.
- [Single rings](ring-corpus.md) gave 33,327 constitutional classes across
  488,250 inputs. Both Java captures agreed with symmetry and RDKit.
- Two Java passes and RDKit agreed on 265,719 synthetic chains. Of 4,999 NCI
  records, all replayed in Java. RDKit rejected eight on valence checks.
  Five failed Java valence, one failed charge and two passed with
  abnormal settings. [Seeded replay](chains.md) checks all records twice. These are development corpora.
- 8587 explicit public targets, 8,630 measured method or constructor entries,
  613 partial components of 748 and zero complete. The [review index](../validation/review-inputs.json)
  binds 1244 inputs and the resource digest. Verify rejects 17 damaged
  evidence variants. The [release rehearsal](release-checks.md) uses synthetic data.
  Independent production authorization remains open.
- [Clean hosted validation](https://github.com/ManuelSe/ocl-rs/actions/runs/50544003742)
  passed at ec8bc9b. The [subsequent workflow](https://github.com/ManuelSe/ocl-rs/actions/runs/50544335838)
  passed both the clean validation and differential jobs. Both also passed
  [at df88c01](https://github.com/ManuelSe/ocl-rs/actions/runs/50670322191). The [186-test workflow](https://github.com/ManuelSe/ocl-rs/actions/runs/50671312413)
  passed both jobs at 6b9485c. The [232-test workflow](https://github.com/ManuelSe/ocl-rs/actions/runs/50673857884)
  passed both jobs at 9f0473c. The [246-test workflow](https://github.com/ManuelSe/ocl-rs/actions/runs/50675239537)
  passed both jobs at 115a009. Both [268-test jobs](https://github.com/ManuelSe/ocl-rs/actions/runs/50676673715)
  passed at 74a64d1. Both jobs also passed at
  [f336ed0](https://github.com/ManuelSe/ocl-rs/actions/runs/50679804426)
  and [9568a38](https://github.com/ManuelSe/ocl-rs/actions/runs/50680146070).
  Eight hosted reports matched local bytes at 9568a38. The earlier
  mechanics variation recurred at f336ed0. The stale input failure at 9216857 was fixed by
  [e5f6cf2](https://github.com/ManuelSe/ocl-rs/actions/runs/50681283500).
  All eight downloaded reports matched there and at
  [6713125](https://github.com/ManuelSe/ocl-rs/actions/runs/50682322643). At
  [accfc1f](https://github.com/ManuelSe/ocl-rs/actions/runs/50682836117) all eight matched again, along with the ring summary.
  [735296d](https://github.com/ManuelSe/ocl-rs/actions/runs/50683286399) reproduced all nine as well. At
  [08e0719](https://github.com/ManuelSe/ocl-rs/actions/runs/50683748161) both corpus summaries matched. Scope and class metrics varied only by the two timer-dependent lines and branches of AbstractForceField.
  No signed scientific exceptions,
  held-out release suite, comprehensive benchmark or Rust implementation.

## Next eligible work

1. Obtain independent dispositions for the [review queue](upstream-review.md).
   Track remaining PRs and review
   chemical interpretation of the eight NCI differences. Keep provisional evidence separate.
2. Review the [inventory reconciliation](inventory-audit.md), classify unmapped signatures, group equivalent overloads with justification
   and extend high-risk cases for pseudoasymmetry, stereo in external reaction records, stochastic
   docking, force-field parameters and depiction with reviewed fonts.
3. Validate release and held-out corpora, extend powered comparisons beyond first returns,
   run domain benchmarks, and challenge the complete positive gate against
   missing or stale signed evidence. Keep Rust blocked until every criterion passes.

OCL-RS changes are pushed to ManuelSe/ocl-rs. The original user brief stays
outside the index. Its contents are tracked in docs/project-brief.md.

### Review interface and checks

The [queue analysis](review-calibration.md#internal-severity) covers
141 distinct examples on five builds. The live and offline review
lists support both directions and keep the draft selected. Navigation
was checked across 695 records with the queue version held fixed during
the HTTP traversal. A simulated approval preserved the selected commit's
revision and text. Individual scores remain local.

[PR 294](https://github.com/Actelion/openchemlib/pull/294) built
locally. Its [Java 11 job](https://github.com/Actelion/openchemlib/actions/runs/52161478225)
failed while resolving the Maven publishing plugin before compilation.
The underlying resolution error is unknown. No change was made to the
patch or to upstream CI.

## Additional December 29 replay

[Run 52490259771](https://github.com/ManuelSe/ocl-rs/actions/runs/52490259771)
passed at 9654ec2. All 2,473 tests replayed on the downloaded artifact.
Reach, scope and domain mutation summaries matched locally. The
[stricter pair checks](review-groups.md#december-29-pair-verification)
reproduced both 440-head trees and the intermediate 435-head tree.
