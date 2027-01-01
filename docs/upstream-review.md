# OpenChemLib review queue · 2026-12-31

All [897 characterizations](../validation/deviations/open.json) remain
pending on the reference pin. Merge and submission status are recorded per finding.
A passing characterization records what happened. Each must
be reviewed when its result changes.

See the [December 27 count and review sample](review-calibration.md)
for the distinction between proposals and confirmed defects.

### December 31 repeated arms

[Repeated chiral branches](repeated-arms.md) exposed a further
case of overlapping mirror matches. The provisional correction
was included in [PR 357](https://github.com/Actelion/openchemlib/pull/357) at S3-A. The superseded revision is blocked.

### December 31 inverse histograms

[torsion-006](torsion-bins.md) is in review at S2-A. The change
is limited to the generated inverse bin indices. The independent
load retry in torsion-005 was included in the integration replay.
The 323 affected arrays correspond to one draft. No change to any
COD record or statistical spline is proposed.

### December 31 chiral rings

[chirality-006](uniform-rings.md) was submitted at S3-A. The
458 affected IDCode patterns and 208 affected exports are observations
of one normalization defect. The earlier meso case is already submitted
as #309. Both changes composed with all other tracked proposals in
four orders. At registration 375 local drafts covered 686 entries,
683 of them pinned. No earlier draft or approval was replaced.

### December 31 peptide sequence

[pdb-021](peptide-order.md) was submitted at S3-A. The review catalog
at registration contained 374 pending proposals covering 685 entries,
682 of them pinned. A further 185 registered cases map to submitted
changes and one to the separate carbon dioxide PR. The insertion-code
change is independent of ligand and water classification. All 450
heads composed in four orders. Keep the #327 ordering warning in force.

### December 31 closest pairs

[smilepair-001](fast-pair.md) pools two faults in a package-private
helper. It is S1-A. The review list has 373 pending proposals for
684 entries, including 681 pinned cases. Of 867 registered cases,
185 map to submitted changes and one to the carbon dioxide PR.

### December 31 component selection

[smilemixture-002](mixture-draw.md) is the third finding in
smilegauss-group-001. Its own rating is S1-A. The pool retains S2-A.
The updated review has 372 pending proposals covering 683 entries,
including 680 pinned cases. Of 866 registered cases, 185 map to
submitted changes and one to the separate carbon dioxide PR.

### December 31 protein configuration

[pdb-020](pdb-residue-stereo.md) was submitted at S3-A. Merge the
residue change before graphedit-004. The [review app](review-groups.md)
lists 87 merged, 76 open and 372 pending proposals. The 682 pending
entries include 679 pinned cases. Another 185 of the 865 cases map to
submitted changes and one to the existing carbon dioxide PR.

### December 31 classifier results and short fragment tables

[PR 356](https://github.com/Actelion/openchemlib/pull/356) for
[reaction-group-017](classifier-output.md) pools three changes to
successful classifications. Its S3-A priority comes from a silent
collision of registry numbers. [complexity-003](complexity-window.md)
is S2-A and checks the minimum regression length. The app holds 87
merged, 76 open and 371 pending proposals covering 681 entries. Of 864
registered characterizations, 185 map to submitted work, 678 to
drafts and one to the existing carbon dioxide PR. The [meso extension](meso-anchor.md)
is additional evidence for canonical-010.

### December 31 MMP image export

The [incomplete PNG](mmp-images.md) is pending as mmp-015 at S1-A in
mmp-group-015 with the other two JSON changes. The queue holds 87
merged, 76 open and 369 pending proposals covering 677 pending entries.
Of 860 registered characterizations, 185 map to submitted work, 674 to
drafts and one to the existing carbon dioxide PR.

### December 30 small-ring flags

[ring-006](cycle-span.md#separate-small-ring-flag-check--ring-006) is
pending at S2-A. The full ring helper correctly reports a size of
three on the reduced graph while the small-ring flag is false. The
change is in ExtendedMolecule flag assignment. The other ring drafts
cover collection construction, ring features and traversal. The new
case is tracked in SmallRingLimitTest.limit.

The new combined tree 6118389b integrated all 445 heads against
46b34fc3 with no conflicts across 487 overlapping pairs. Both ordinary
and squashed orders matched. The app holds 87 merged, 76 open and
369 pending proposals covering 676 pending entries. Of the 859 registered
characterizations, 185 map to submitted work, 673 to drafts and one
to the existing carbon dioxide PR.

### December 30 CDX interoperability

The [CDX OR type](cdx-enhanced-stereo.md) is pending as cdx-016.
The code point and independent read failure support S2-A. The S1-B
coordinate scaling change in cdx-001 can be evaluated separately.
PRs 302 and 341 already cover different atom fields and bond orders.
No revision to either approved submission was needed.

The combined check against 46b34fc3 covered 444 heads and 477
overlapping pairs with no conflict. Both orders of ordinary and
squashed integration gave tree b64b5697. The local snapshot contained
87 merged, 76 open and 368 pending proposals covering 675 pending
entries. The 157 existing groups are preserved. The count includes
additional checks outside the main discrepancy registry. The register
itself links 185 entries to submitted changes, 672 to drafts and one
to the existing carbon dioxide PR.

### December 30 numerical review

[numerical-001](svd-panel.md) adds one local S2-A proposal for
NumericalRecipes. The cause and the solution check belong together.
No other proposal changes that file. Against 46b34fc3 all 443 heads
integrated in both orders with and without squash. All 474 overlapping
pairs passed the pair checks. The resulting tree was 55c78c9b.
At this snapshot there were 87 merged, 76 open and 367 awaiting review.
The pending proposals contain 674 entries. The pre-existing hold on
molfile-003 remains in effect.

### December 29 through PR 351

87 merged, 76 open, 366 awaiting review. Of the latter, 157 grouped
drafts and 209 singles cover 673 entries. The reaction-016 retry
and editorstate-002 immediate undo cases are additional checks within
the classifier and editor proposals respectively.
Every pending severity and
confidence record matches the current draft commit. PRs 300–351 were
checked against approved text, head commits, filenames and blobs.
The smallest gap across the 143 automated submissions was 74 seconds.
See the [integration results and hold](review-groups.md#december-29-compatibility-check).

The app includes [mcsreuse-001](parallel-fragments.md), a standalone
sequential MCS check outside the main JUnit registry. It remains pending
alongside the registered cases. Its separate execution time and evidence
must be reviewed before any release decision.

### Confidence review after PR 299

The [local audit](review-calibration.md#confidence-audit-after-pr-299)
covers the original 428 decisions. The app tracks 111 submissions and
427 drafts. PR 299 was checked against the approved title, body,
head commit and changed files.

### Grouped drafts after PR 298

The [group register](review-groups.md) maps 266 original drafts to
109 combined proposals. With 319 standalone drafts the queue now
contains 428 drafts. The pinned registry, individual controls and 110
submitted records are unchanged. Keep molfile-003 on hold for PR 280.

### Review app reconciliation at build 210

Before PR 292, 106 pinned findings linked to submissions, 588 to
drafts and one to upstream PR 186. The app had 103 submissions
and 592 drafts. Each draft included a Java example. The separate
[severity scale](review-calibration.md#internal-severity) is for local
triage. The 010 list change depends on the 011 hydrogen correction.

Through PR 298 the app records 110 submissions and 585 drafts.
The new submissions were checked against the approved text, patch
commit and individual file contents. The shortest measured interval
between automated submissions was 74 seconds.

### Review app reconciliation at build 208

The 694 pin characterizations and 694 app entries happen to have
equal totals. They are different sets. Of the characterizations, 106
are linked to submissions, 587 to drafts and one to upstream PR 186.
The app contains 103 submissions and 591 drafts, including seven
documentation changes and two later-version regressions across the
two queues. Related cases can share a proposal. The HTTP and offline
copies were checked, including the raw and rendered bodies of the
latest drafts. Every pending proposal has a fenced Java example.

### Review app reconciliation at build 201

Of the 684 findings, 106 are linked to submitted proposals and 577
to local drafts. Carbon dioxide is covered by the earlier upstream
[PR 186](https://github.com/Actelion/openchemlib/pull/186). The 103 submissions and 580 drafts
include six documentation proposals and two regressions specific to
later revisions outside the pin registry. All 683 entries were checked in the local web app and the offline copy.
Every pending draft includes a fenced Java example. This is a snapshot
of the queue. The counts change as reviews are received.

### Review app reconciliation at build 165

There are 601 findings on the pin. Of these, 106 are linked to submitted
proposals, 494 to local drafts and one to the existing upstream
[PR 186](https://github.com/Actelion/openchemlib/pull/186) for carbon
dioxide. These counts describe review routing only.

The 600 review entries include 103 submissions and 497 pending drafts.
Each pending body contains a fenced Java example. The first nine proposals
use names from before the numeric IDs and can be matched by PR 188–196.
The following entries cover several findings or use another identifier.

| Review entry | Pinned findings |
| --- | --- |
| interaction-003 | interaction-001, interaction-002 |
| pdb-005 | pdb-001, pdb-003, pdb-005 |
| cip-001 | cip-001, cip-002 |
| chirality-002 | chirality-002, chirality-003 |
| flexophore-002 | flexophore-002, flexophore-004 |
| tautomer-001 | tautomer-001, tautomer-002, tautomer-003 |

Eight review entries have no matching ID on the pin. These are cip-003,
flexophore-003, geometry-002, radii-001, reactor-005, ring-003,
srsearch-004 and substructure-002. Keep them out of the pinned total.

### Findings

| ID | Observation and expected result | Follow-up |
|---|---|---|
| graph-001 | Stale bond order after upgrading an existing bond. Count four H on ethene. | [PR 188](https://github.com/Actelion/openchemlib/pull/188) merged |
| graph-002 | Cached sulfur IDCode depends on when abnormal valence is set. Require fresh identity. | [PR 189](https://github.com/Actelion/openchemlib/pull/189) merged |
| search-001 | Switching isotope or charge mode on a reused searcher can retain earlier matches. Match the fresh result. | [PR 190](https://github.com/Actelion/openchemlib/pull/190) merged · [Controls](search.md) |
| reaction-001 | A validated atom bijection fails the perfect mapping predicate. Allow the highest assigned key. | [PR 191](https://github.com/Actelion/openchemlib/pull/191) merged · [Controls](search.md) |
| shape-001 | Pure shape Tanimoto is zero for identical carbon volumes without points. Expect one. | [PR 192](https://github.com/Actelion/openchemlib/pull/192) merged · [Controls](shape.md) |
| shape-002 | A decoded simple donor loses its center and type. Preserve both. | [PR 193](https://github.com/Actelion/openchemlib/pull/193) merged · [Controls](shape.md) |
| depiction-001 | Carbon foreground matches an opaque highlight. Require distinguishable fills. | [PR 194](https://github.com/Actelion/openchemlib/pull/194) merged · [Controls](depiction.md) |
| axial-001 | Recomputing helpers changes axial OR to ABS. Preserve group membership. | [PR 195](https://github.com/Actelion/openchemlib/pull/195) merged · [Controls](axial.md) |
| rxn-001 | A truncated RXN V3000 record succeeds despite missing declared products. Reject incomplete input. | [PR 196](https://github.com/Actelion/openchemlib/pull/196) merged · [Controls](reaction-files.md) |
| reaction-002 | The maximum map remains 8 after compaction or removal. Recompute it as 2 or 0 respectively. | [PR 204](https://github.com/Actelion/openchemlib/pull/204) merged · [Controls](reaction-audit.md) |
| reaction-003 | Swapping two ligands reverses retention and inversion flags. Compare configuration in mapped neighbor order. | [PR 205](https://github.com/Actelion/openchemlib/pull/205) merged · [Controls](reaction-audit.md) |
| reaction-004 | An extracted reactant IDCode includes the first product. Stop at the side delimiter. | [PR 206](https://github.com/Actelion/openchemlib/pull/206) merged · [Controls](reaction-audit.md) |
| force-001 | Two MMFF position gradients omit the spring constant. Scale the derivative by k. | [PR 197](https://github.com/Actelion/openchemlib/pull/197) merged · [Controls](model-audit.md) |
| force-002 | The external restraint writes at offset a. Accumulate at offset 3a. | [PR 198](https://github.com/Actelion/openchemlib/pull/198) merged · [Controls](model-audit.md) |
| shape-003 | A thread copy loses the single-pose mode and similarity settings. Preserve the configured behavior. | [PR 207](https://github.com/Actelion/openchemlib/pull/207) merged · [Controls](model-audit.md) |
| io-001 | Both MOL writers lose the minimum of three hydrogens and V2000 shifts the map. Preserve the query and map. | [PR 199](https://github.com/Actelion/openchemlib/pull/199) merged · [Controls](io-audit.md) |
| io-002 | V3000 input silently drops element 17 of an allowed list. Preserve the full list or reject unsupported input. | [PR 200](https://github.com/Actelion/openchemlib/pull/200) merged · [Controls](io-audit.md) |
| io-003 | A V3000 DAT label moves from carbon to oxygen after atom IDs are permuted. Resolve file IDs for labels as for bonds. | [PR 201](https://github.com/Actelion/openchemlib/pull/201) merged · [Controls](io-audit.md) |
| matrix-001 | A nonpositive matrix produces a positive maximum. Return the greatest input value. | [PR 202](https://github.com/Actelion/openchemlib/pull/202) merged · [Controls](matrix-audit.md) |
| matrix-002 | Subset means use the full matrix height. Divide by the number of selected rows. | [PR 203](https://github.com/Actelion/openchemlib/pull/203) merged · [Controls](matrix-audit.md) |
| descriptor-001 | The similarity drops from 0.5 to 0.0 when both count vectors are scaled by 2^29. Scaling both vectors by the same positive factor should preserve 0.5. | [Controls](descriptor-audit.md) · [PR 208](https://github.com/Actelion/openchemlib/pull/208) merged |
| descriptor-002 | Changing the original handler also changes the score returned by an existing copy. A thread-safe copy should retain the correction factor it had when created. | [Controls](descriptor-audit.md) · [PR 209](https://github.com/Actelion/openchemlib/pull/209) merged |
| descriptor-003 | Both decode overloads throw ArrayIndexOutOfBoundsException on the handler’s own failure marker. The decoded marker should be recognized by calculationFailed(). | [Controls](descriptor-audit.md) · [PR 210](https://github.com/Actelion/openchemlib/pull/210) merged |
| interaction-001 | The HBTerm oxygen x gradient at 2.3 Å is −22.5 and metal gradients also reverse for two neighbours. The oxygen x derivative is +7.5 and each metal gradient must agree with finite differences. | [Controls](interaction-audit.md) · [PR 211](https://github.com/Actelion/openchemlib/pull/211) merged |
| interaction-002 | At 95 degrees both metal terms give an unweighted carbon x derivative of about +4.72. The carbon x derivative of the metal score should be approximately −28.30. | [Controls](interaction-audit.md) · [PR 211](https://github.com/Actelion/openchemlib/pull/211) merged |
| smiles-001 | The SMARTS writer changes a nitrogen and oxygen exclusion into an inclusion list. The query must match carbon and reject nitrogen and oxygen after a round trip. | [Controls](smiles-audit.md) · [PR 214](https://github.com/Actelion/openchemlib/pull/214) merged |
| smiles-002 | Mapped SMARTS output drops bond order alternatives and ring restrictions. Atom maps must be preserved without changing which bonds match. | [Controls](smiles-audit.md) · [PR 213](https://github.com/Actelion/openchemlib/pull/213) merged |
| smiles-003 | A sign-only SMARTS query is written with two charge signs and read as a charge of magnitude two. The writer's existing unit-charge approximation must emit one sign. | [Controls](smiles-audit.md) · [PR 212](https://github.com/Actelion/openchemlib/pull/212) merged |
| alignment-001 | One extra unmapped point shifts four already matching atoms by 1 Å. The mapped RMSD should remain zero when an unmapped point is added. | [Controls](alignment-audit.md) · [PR 221](https://github.com/Actelion/openchemlib/pull/221) merged |
| alignment-002 | Multiplying the identity by a 90° rotation gives squared norm 0.75. The unit rotation should be unchanged by the identity. | [Controls](alignment-audit.md) · [PR 220](https://github.com/Actelion/openchemlib/pull/220) merged |
| alignment-003 | A 270° rotation around positive z sends the unit x vector to positive y. A 270° rotation should send the unit x vector to negative y. | [Controls](alignment-audit.md) · [PR 219](https://github.com/Actelion/openchemlib/pull/219) merged |
| pdb-001 | Both oxygen atoms in terminal glycine receive the name, serial and coordinates of O. The single-bonded oxygen should use the supplied OXT record. | [Controls](pdb-audit.md) · [PR 222](https://github.com/Actelion/openchemlib/pull/222) merged |
| pdb-002 | Methanol with a shared carbon and alternate oxygen positions is reduced to carbon alone. One oxygen position and the shared carbon should both be retained. | [Controls](pdb-audit.md) · [PR 218](https://github.com/Actelion/openchemlib/pull/218) merged |
| pdb-003 | Cysteine lookup returns null and the peptide link after cysteine is missing in Cys–Gly. The template should resolve for all three spellings and preserve SG, OXT and backbone connectivity. | [Controls](pdb-audit.md) · [PR 222](https://github.com/Actelion/openchemlib/pull/222) merged |
| pdb-004 | Extraction throws NoSuchElementException when only ligand or water records are present. Ligand and water groups should be returned without requiring a protein. | [Controls](pdb-audit.md) · [PR 217](https://github.com/Actelion/openchemlib/pull/217) merged |
| prediction-001 | A reused predictor returns the previous molecule’s fragment details after a no-match result or cancellation. No previous fragments should be returned when the latest calculation has no details. | [Controls](prediction-audit.md) · [PR 216](https://github.com/Actelion/openchemlib/pull/216) merged |
| prediction-002 | A single point is assigned globularity 1, and an exactly collinear unit pair has positive thickness. The existing zero-width guard should return NaN for a point, and a unit line should have zero thickness. | [Controls](prediction-audit.md) · [PR 215](https://github.com/Actelion/openchemlib/pull/215) merged |
| pdb-005 | A terminal glycine with four records and no OXT is assembled with five atoms and two copies of the same oxygen. Each supplied atom should occur once, while internal residues should still support peptide bonds. | [Controls](pdb-audit.md) · [PR 222](https://github.com/Actelion/openchemlib/pull/222) merged |
| substructure-001 | Switching from overlapping to unique matches loses one bond class in butane or throws on manually built graphs. Both terminal and central bond classes should be counted regardless of the preceding count mode. | [Controls](substructure-audit.md) · [PR 225](https://github.com/Actelion/openchemlib/pull/225) merged |
| substructure-003 | A query with one absolute centre and an AND or OR pair throws while the relative group list is filled. The absolute centre must match and the two grouped centres must keep their relative configuration. | [Controls](substructure-audit.md) · [PR 224](https://github.com/Actelion/openchemlib/pull/224) merged |
| cip-001 | The heavier methyl carbon outranks a lighter hydroxymethyl carbon, reversing the R/S and E/Z assignments. The oxygen in the next sphere must decide priority before any carbon isotope masses are compared. | [Controls](cip-audit.md) · [PR 226](https://github.com/Actelion/openchemlib/pull/226) merged |
| cip-002 | A CD2CH3 branch outranks CH2CH2OH because explicit D atoms are counted before plain hydrogen. Both branches start with C,H,H, so the next oxygen must decide priority before isotope mass. | [Controls](cip-audit.md) · [PR 226](https://github.com/Actelion/openchemlib/pull/226) merged |
| alignmentshape-001 | The final flexible Tversky score matches a rescore with the two molecules reversed. The order of the rigid reference and flexible fit should be preserved in the final score. | [Controls](shape-alignment-audit.md) · [PR 233](https://github.com/Actelion/openchemlib/pull/233) merged |
| alignmentshape-002 | The weight-only constructor generates conformers and accepts planar input. The supplied 3D conformation should be used by all three single-conformation constructors. | [Controls](shape-alignment-audit.md) · [PR 232](https://github.com/Actelion/openchemlib/pull/232) merged |
| alignmentshape-003 | A requested weight of 0.25 is reported by the handler, while a weight of 0.5 is used in scoring. The supplied weight should be applied to the pharmacophore contribution. | [Controls](shape-alignment-audit.md) · [PR 231](https://github.com/Actelion/openchemlib/pull/231) merged |
| alignmentshape-004 | An identity transform moves the fit volume by 2.295 Å. A separate rigid search reports a near-perfect match while the returned atoms are displaced. A fixed identity pose should remain unchanged and the returned transformation should reproduce the scored pose. | [Controls](shape-alignment-audit.md) · [PR 230](https://github.com/Actelion/openchemlib/pull/230) merged |
| standardization-001 | Neutralisation returns +1 for a neutral product when the negative oxygen is visited before the negative carbon. The return value should equal the sum of the final atom charges in either atom order. | [Controls](standardization-audit.md) · [PR 229](https://github.com/Actelion/openchemlib/pull/229) merged |
| standardization-002 | Standardising azide leaves a net positive charge even when residual charge is prohibited. A single proton should bring the charge from −1 to zero. | [Controls](standardization-audit.md) · [PR 228](https://github.com/Actelion/openchemlib/pull/228) merged |
| standardization-003 | An acidic oxygen is given charge −1 while its explicit proton remains bonded. Deprotonating the oxygen should remove one hydrogen and leave a single bond to carbon. | [Controls](standardization-audit.md) · [PR 227](https://github.com/Actelion/openchemlib/pull/227) merged |
| alignmentshape-005 | The first trial is compared with a translation in Å. The final coordinates match a 50-step replay initialized with that translation. Both sides of the first acceptance decision should be similarity scores. | [Controls](flexible-search-audit.md) · [PR 235](https://github.com/Actelion/openchemlib/pull/235) merged |
| alignmentshape-006 | Both the copy constructor and clone() throw a NullPointerException during force-field setup. A working evaluator should have a working copy in the same pose, with independently movable coordinates. | [Controls](flexible-search-audit.md) · [PR 234](https://github.com/Actelion/openchemlib/pull/234) merged |
| atomtype-001 | Positive atom type counts yield negative weights when their sum crosses the signed 32-bit limit. Two equal positive counts should each give a weight of 1. | [Controls](atom-type-audit.md) · [PR 236](https://github.com/Actelion/openchemlib/pull/236) merged |
| linear-001 | The LU constructor reads past the last row for an input with more columns than rows. A 2 × 3 input should give a 2 × 2 lower factor and a 2 × 3 upper factor whose product reconstructs the pivoted input. | [Controls](linear-algebra-audit.md) · [PR 237](https://github.com/Actelion/openchemlib/pull/237) merged |
| formula-001 | Water equals hydrogen sulfide. Methane equals methanol in one direction and an array exception is thrown in the other. The same elements and counts must match in both directions, and equal formulas must have equal hashes. | [Controls](formula-audit.md) · [PR 239](https://github.com/Actelion/openchemlib/pull/239) merged |
| formula-002 | The absolute mass contribution of deuterium is 2.0140 Da, over 0.0001 Da below the NIST value. Each deuterium should contribute 2.014102 Da when rounded to six decimal places. | [Controls](formula-audit.md) · [PR 238](https://github.com/Actelion/openchemlib/pull/238) merged |
| transform-001 | Transformation.decode throws IllegalArgumentException for each standalone rotation, scaling and translation emitted by encode(). All three standalone transformations should decode and re-encode unchanged. | [Controls](transform-panel.md) · [PR 244](https://github.com/Actelion/openchemlib/pull/244) merged |
| transform-002 | An empty sequence is encoded as a single closing brace. A subsequent translation in a nested sequence is lost on decoding. An empty sequence should encode as {} and leave subsequent operations intact. | [Controls](transform-panel.md) · [PR 243](https://github.com/Actelion/openchemlib/pull/243) merged |
| transform-003 | A sequence constructed from quaternion (2,0,0,0) divides coordinates by four. The quarter turn (1,0,0,1) also changes direction incorrectly. Nonzero scalar multiples of a unit rotor should preserve the same rotation, as before 4ddba5af. | [Controls](transform-panel.md) · [PR 242](https://github.com/Actelion/openchemlib/pull/242) merged |
| bit-index-001 | BitUtils and IntVec both accept negative bit indices. Writing to −1 changes bit 31, and reading −32 throws. Reject negative offsets before indexing, including −1 and Integer.MIN_VALUE. | [Controls](bitvector-panel.md) · [PR 240](https://github.com/Actelion/openchemlib/pull/240) merged |
| similarity-001 | The integer Tanimoto score for [65536] and [16384] is −4/3. The first vector compared with itself gives NaN. The score must remain 4/13 after both inputs are scaled by 16384. Self-similarity must remain 1. | [Controls](bitvector-panel.md) · [PR 241](https://github.com/Actelion/openchemlib/pull/241) merged |
| descriptor-004 | A second encoder can see the first decoding table while the other table is still null. Decoding the count 9 then throws. Separate encoders must decode 9 on both threads, including at first use. | [Controls](publication-audit.md) · [PR 245](https://github.com/Actelion/openchemlib/pull/245) merged |
| force-003 | An MMFF gradient component of 200 becomes 2, yet the reported scale is 0.1. A one-step quadratic example reports convergence too early. Return the full factor 0.01 and apply it in the convergence test. | [Controls](scale-gradient-audit.md) · [PR 246](https://github.com/Actelion/openchemlib/pull/246) merged |
| canonical-001 | When a 33-bit field starts after 62 bits, the values 0 and 2 compare equal in CanonizerBaseValue. Keep all 32 trailing bits and rank 2 above 0. | [Controls](canonical-audit.md) · [PR 247](https://github.com/Actelion/openchemlib/pull/247) merged |
| assignment-001 | Minimum assignment for rows [-2,0] and [-1,0] repeats the same two steps indefinitely. Select columns 0 and 1 for a total cost of −2. | [Controls](assignment-panel.md) · [PR 252](https://github.com/Actelion/openchemlib/pull/252) merged |
| ionization-001 | With implicit H, both ionizable group detectors read a third carbon neighbour in formic acid and throw. Return one negative feature at the carboxyl carbon. | [Controls](ionization-panel.md) · [PR 251](https://github.com/Actelion/openchemlib/pull/251) merged |
| ionization-002 | The 2D detector reads neighbour zero of a water oxygen with implicit H and throws. Skip the acid search for an unconnected oxygen and retain the formal charge check. | [Controls](ionization-panel.md) · [PR 250](https://github.com/Actelion/openchemlib/pull/250) merged |
| ionization-003 | The 2D detector marks the saturated carbon in C=NCN as an amidine. Reversing the traversal marks both nitrogens. Count C=N bonds separately at each candidate carbon. | [Controls](ionization-panel.md) · [PR 249](https://github.com/Actelion/openchemlib/pull/249) merged |
| reaction-005 | A combined reaction record loses 3D coordinates or throws when a coordinate prefix is read as a field separator. Preserve the same geometry and catalyst as the separate fields. | [Controls](reaction-3d.md) · [PR 248](https://github.com/Actelion/openchemlib/pull/248) merged |
| docking-001 | IdoScore.updateState throws an AssertionError with assertions enabled and an ArrayIndexOutOfBoundsException otherwise. Copy all 15 Cartesian coordinates of the translated methane ligand into the force field. | [Controls](dock-ranking.md) · [PR 256](https://github.com/Actelion/openchemlib/pull/256) merged |
| docking-002 | ChemPLP reports a z rotation derivative of +0.8 for a contact unchanged by rotation. Zero torque for a central carbon contact at the ligand rotation center. | [Controls](dock-ranking.md) · [PR 255](https://github.com/Actelion/openchemlib/pull/255) merged |
| docking-003 | The restraint gradient omits the spring constant and starts at index atom. The slope is k times the excess displacement and the three components start at index 3 * atom. | [Controls](dock-ranking.md) · [PR 254](https://github.com/Actelion/openchemlib/pull/254) merged |
| force-004 | At π − 0.000005 radians the projected butane torsion gradient gives +7.27 × 10⁻¹¹ kcal/mol per radian. Both the analytic energy derivative and finite differences give −1.45375 × 10⁻⁵ kcal/mol per radian. | [Controls](torsion-parameters.md) · [PR 253](https://github.com/Actelion/openchemlib/pull/253) merged |
| chirality-001 | The two mirror images have different IDCodes, but both are classified as meso. Each fully specified molecule is a known enantiomer. | [Controls](pseudo-stereo.md) · [PR 257](https://github.com/Actelion/openchemlib/pull/257) merged |
| chirality-002 | With two R arms and one S arm the molecule is called meso. With one R and two S arms an extra center with unknown parity is counted. Both are known enantiomers. The shared carbon has no stereochemistry because two of its arms are identical. | [Controls](mirror-balance.md) · [PR 258](https://github.com/Actelion/openchemlib/pull/258) merged |
| chirality-003 | Four absolute groups are encoded as three ABS and one AND. The decoded molecule is reported as a racemate. The single meso form keeps all four absolute assignments. | [Controls](mirror-balance.md) · [PR 258](https://github.com/Actelion/openchemlib/pull/258) merged |
| molfile-001 | The V2000 reader and direct parity preparation throw ArrayIndexOutOfBoundsException when an explicit H follows two tied F neighbors of phosphorus. The six-atom graph passes validation. Equal F ligands preclude E/Z and either drawing has the same identity as the implicit-H form. | [Controls](molfile-parity.md) · [PR 262](https://github.com/Actelion/openchemlib/pull/262) merged |
| torsion-001 | With both torsion flags and a span of 15°, two equally frequent peaks at 4° and 6° stay separate. The pair should be merged at 5°, just as when the flags are requested separately. | [Controls](conformer-api.md) · [PR 261](https://github.com/Actelion/openchemlib/pull/261) merged |
| torsion-002 | An inverted lookup between two mode loads leads to a NullPointerException in get72BinCounts or mergeTorsions. A 71° inverted peak and 72 bins should be available after both modes are loaded, regardless of the earlier lookup. | [Controls](conformer-api.md) · [PR 260](https://github.com/Actelion/openchemlib/pull/260) merged |
| torsion-003 | Inverted peaks can reach 534°. A peak at 0° can become 360°. All peaks should lie in [0°, 360°) with their reflected ranges and frequencies. | [Controls](conformer-api.md) · [PR 259](https://github.com/Actelion/openchemlib/pull/259) merged |
| mmp-001 | Byte export throws ArrayIndexOutOfBoundsException for pentane and skips a benzene hydrogen replacement. Every key and value should match the UTF-8 bytes of the corresponding string row. | [Controls](mmp-fragments.md) · [PR 263](https://github.com/Actelion/openchemlib/pull/263) merged |
| mmp-002 | A one-carbon linker between two four-carbon keys is counted as two. A three-carbon key also passes the four-heavy-atom threshold when D or T is attached. The linker contributes one heavy atom. The three fragments account for the nine original carbons. Hydrogen isotopes have atomic number one. | [Controls](mmp-fragments.md) · [PR 266](https://github.com/Actelion/openchemlib/pull/266) merged |
| mmp-003 | After renumbering the terminal atoms or the cut bonds, the C–N linker reconstructs FCCCNCCCCCl. Reattaching the two keys should recover FCCCCNCCCCl regardless of atom and bond order. | [Controls](mmp-fragments.md) · [PR 264](https://github.com/Actelion/openchemlib/pull/264) merged |
| mmp-004 | Reading an MMP file with four required molecule columns and no numeric properties throws ArrayIndexOutOfBoundsException. Read all molecule rows with an empty property array. | [Controls](mmp-reader.md) · [PR 265](https://github.com/Actelion/openchemlib/pull/265) merged |
| sd-001 | CompoundFileParser.createParser throws NullPointerException for valid .sdf.gz and .sdf.zip inputs and unsupported file types. Open both compressed SD formats and return null when no appropriate reader can be opened. | [Controls](sd-reader.md) · [PR 267](https://github.com/Actelion/openchemlib/pull/267) merged |
| sd-002 | When a descriptor factory returns null, calculation or decoding can throw NullPointerException. Return null when a descriptor handler is unavailable. | [Controls](sd-reader.md) · [PR 268](https://github.com/Actelion/openchemlib/pull/268) merged |
| sd-003 | SD and DWAR report open after closing. The legacy ODE reader reports closed while reading and ignores an explicit close. Expose the actual parser state and close the underlying reader when close() is called. | [Controls](sd-reader.md) · [PR 269](https://github.com/Actelion/openchemlib/pull/269) merged |
| force-005 | For opposite vectors (1,1,1) and (−1,−1,−1) the cosine rounds to −1.0000000000000002 and the angle becomes NaN. The angle should be π radians and the MMFF linear C–C≡N angle-bend energy should be zero. | [Controls](vector-geometry.md) · [PR 270](https://github.com/Actelion/openchemlib/pull/270) merged |
| force-006 | MMFF Vector3.equals can declare two vectors equal while their hash codes differ. The comparison also fails transitivity. Use a transitive equality relation compatible with hashCode and preserve the documented tolerance in an explicit proximity comparison. | [Controls](vector-geometry.md) · [PR 271](https://github.com/Actelion/openchemlib/pull/271) merged |
| idcoords-001 | A horizontal F–Cl bond of relative length 1.5 is decoded by parseCoordinates() with length 1.26316 and a nonzero y difference. The coordinate-only path should reproduce the full decoder on the same canonical graph. | [Controls](coordinate-decoding.md) · [PR 273](https://github.com/Actelion/openchemlib/pull/273) merged |
| conformerset-001 | The byte-array ConformerSet constructor uses index −1 after the last pose in a multi-pose record and after a single pose with the enantiomer suffix. Read the same poses and reflected copies as the String constructor. | [Controls](conformer-set.md) · [PR 272](https://github.com/Actelion/openchemlib/pull/272) merged |
| correlation-001 | Two columns of different lengths are reported as having three valid pairs after an earlier calculation on two three-row columns. No rows were used for a mismatched pair. Counts for equal lengths should reflect the valid rows even if there are too few to calculate a coefficient. | [Controls](statistics-audit.md) · [PR 285](https://github.com/Actelion/openchemlib/pull/285) open |
| doublearray-001 | Constructing a DoubleArray from an int array raises ArrayStoreException. Every int is exactly representable as a double. The same ordered values should be available as with the IntArray constructor. | [Controls](statistics-audit.md) · [PR 286](https://github.com/Actelion/openchemlib/pull/286) open |
| doublearray-002 | Appending a value immediately after median() raises ArrayIndexOutOfBoundsException. Adding 4 to a column containing 2 should give a median of 3 regardless of whether the previous median was read. | [Controls](statistics-audit.md) · [PR 287](https://github.com/Actelion/openchemlib/pull/287) open |
| doublearray-003 | DoubleArray.toList() includes unused slots and still returns old values after clear(). The list should have size() entries in insertion order and be empty after clear(). | [Controls](statistics-audit.md) · [PR 288](https://github.com/Actelion/openchemlib/pull/288) open |
| doublearray-004 | When the source and destination are the same nonempty DoubleArray with spare capacity, the loop keeps extending its own bound. Append the original values once and return the last index. | [Controls](statistics-audit.md) · [PR 289](https://github.com/Actelion/openchemlib/pull/289) open |
| graph-003 | Copying the first endpoint of a metal-ligand bond in isolation adds a self-loop, a link to an unrelated atom or an invalid endpoint. Only bonds between two copied atoms belong to the fragment. | [Controls](traversal.md) · [PR 290](https://github.com/Actelion/openchemlib/pull/290) open |
| graph-004 | Repeating getFragmentAtoms for ethane gives size 1. Switching to water leaves both carbons marked. Return the size and membership of the component containing the requested root on every call. | [Controls](traversal.md) · [PR 291](https://github.com/Actelion/openchemlib/pull/291) open |
| molfile-002 | A pair of stereocentres with known relative configuration is split into two independent racemic centres on writing and reading a V2000 molfile. Retain wedges for the largest AND group, as specified in the writer comment. | [Controls](reaction-stereo.md) · [PR 283](https://github.com/Actelion/openchemlib/pull/283) open |
| rxn-002 | A V2000 RXN with ten reactants and one product reads back as one reactant and no products when the embedded OCL code is skipped. Write the two counts in adjacent three-character fields so every declared participant is recovered. | [Controls](reaction-stereo.md) · [PR 284](https://github.com/Actelion/openchemlib/pull/284) open |
| io-004 | M RBC 3 in V2000 and RBCNT=3 in V3000 both yield the chain-only mask. Ethane is matched and norbornane is rejected. Match both norbornane bridgeheads and reject both ethane carbons. | [Controls](mol-query.md) · [PR 281](https://github.com/Actelion/openchemlib/pull/281) open |
| io-005 | The same two elements in reverse order stop matching. An exclusion of oxygen and carbon can accept a target list containing carbon. Atom list order must be immaterial to set inclusion, exclusion and canonical identity. | [Controls](mol-query.md) · [PR 282](https://github.com/Actelion/openchemlib/pull/282) open |
| coordinates-001 | Two finite nonzero collinear vectors give a cosine one step outside the valid interval. The angle, probe score and angle restraint energy are NaN. Opposite directions give −1 and an angle of 180 degrees. For the selected carbonyl oxygen, full contact and hydrogen bond terms sum to −4. | [Controls](probe-scoring.md) · [PR 279](https://github.com/Actelion/openchemlib/pull/279) open |
| io-006 | SUBST=1 on the carbon in a C–O query rejects methanol and accepts ethanol in V3000. V2000 ignores the equal count. Accept methanol and reject ethanol. Methanol has one non-hydrogen neighbour on carbon, ethanol has two on the carbon bonded to oxygen. | [Controls](mol-substitution.md) · [PR 280](https://github.com/Actelion/openchemlib/pull/280) open |
| flexophore-001 | Copying an empty DistHist throws NullPointerException. Both empty constructors should yield an independent zero-length copy. | [Controls](flexophore-index.md) · [PR 277](https://github.com/Actelion/openchemlib/pull/277) open |
| flexophore-002 | The last distinct cluster is omitted. Include every distinct membership once. | [Controls](flexophore-clusters.md) · [PR 275](https://github.com/Actelion/openchemlib/pull/275) open |
| flexophore-004 | Adding a new type to a finalized PPNode can exceed its storage. Reserve space before writing. | [Controls](flexophore-clusters.md#flexophore-004-and-the-combined-proposal) · shared with flexophore-002 · [PR 275](https://github.com/Actelion/openchemlib/pull/275) open |
| search-002 | NaN is accepted for structure, reaction centre and periphery cutoffs. Each threshold must be inside its declared range. | [Controls](search-execution.md) · local review |
| search-003 | Validation requires a query even in the two modes for external criteria alone. A missing query is valid in TYPE_NO_STRUCTURE and TYPE_NO_REACTION. | [Controls](search-execution.md) · local review |
| search-004 | The retron getter returns null after a fingerprint is supplied. The corresponding retron fingerprint should be returned. | [Controls](search-execution.md) · local review |
| search-005 | Two matches are returned for a limit of one, with successful status. Only one match should be returned and the count limit reported. | [Controls](search-execution.md) · local review |
| search-006 | For 2,048 rows no range is announced and the updates are −2,047 and −1,023. Progress should be based on the same row count as the work queue. | [Controls](search-execution.md) · local review |
| search-007 | A status request from a row callback throws ArrayIndexOutOfBoundsException. The active state should be reported as running. | [Controls](search-execution.md) · local review |
| enumeration-001 | An AND group spanning a tetrahedral centre and a biaryl axis is enumerated as two independent choices. Both relative configurations are returned. The centre and axis must be inverted together. Two mirror images are expected, or one when enantiomers are skipped. | [Controls](stereo-enumeration.md) · [PR 335](https://github.com/Actelion/openchemlib/pull/335) open |
| enumeration-002 | At 31 independent choices a negative count is returned. At 32 the reported count is 1. A count larger than the signed int return type can hold must be reported as unrepresentable. | [Controls](stereo-enumeration.md) · local review |
| enumeration-003 | isCorrectStereoIsomer accepts the opposite tetrahedral, alkene or biaryl configuration at an already assigned site. Only the original configuration should be accepted at a fixed site, including in the presence of other varying sites. | [Controls](stereo-enumeration.md) · [PR 335](https://github.com/Actelion/openchemlib/pull/335) open |
| force-007 | Chlorine at its equilibrium distance of 2.02 Å has zero energy and gradient. minimise() returns 2. Return 0 and leave both atoms in place. A shorter or longer bond would increase the energy. | [Controls](mmff-initial-minimum.md) · local review |
| endian-001 | A negative length is reported on standard error. The call returns normally with the buffer unchanged. The DataInput contract requires an IndexOutOfBoundsException for a negative length. | [Controls](little-endian-streams.md) · local review |
| endian-002 | For A, CR, B, C the line is A, the bulk read returns C and the next typed read returns B. B should be returned first. A lone carriage return terminates the line without consuming the next record. | [Controls](little-endian-streams.md) · local review |
| doublevec-001 | An ArrayIndexOutOfBoundsException is printed when a partial block is read. A short second vector also produces a partial sum. Equal lengths should be handled quietly. An attempt to read beyond a shorter second vector should propagate the declared exception. | [Controls](doublevec.md) · local review |
| doublevec-002 | An old self-product is used after a write. Vectors without a stored product yield NaN even for identical nonzero inputs. The inverse metric and the direct distance should agree for current entries, including changes made through an exposed array. | [Controls](doublevec.md) · local review |
| doublevec-003 | A common prefix is treated as a tie in one direction. A NaN is treated as tied with every finite value. A proper prefix sorts before a longer vector. Tied vectors must compare the same way against a third vector. | [Controls](doublevec.md) · local review |
| angle-001 | Neither direction is recognized across the wrap boundary. 170° is smaller than −170° along the shorter arc. The reverse comparison should agree. | [Controls](util-angle.md) · local review |
| angle-002 | The primitive overload returns 2π for 4π minus 0. The object overload returns 0. Both representations denote the same direction and should give zero. | [Controls](util-angle.md) · local review |
| angle-003 | Construction from 2⁶⁰ radians never progresses. At 128 turns a small residual is already visible. Normalize a finite input to [−π, π) in bounded time using the existing double-precision period. | [Controls](util-angle.md) · local review |
| idparser-001 | The count pair describes the first IDCode even though the atom-only lookup and the full parser read the second molecule. At the start of the ethane record, two atoms and one bond should be returned. | [Controls](idcode-parser.md) · local review |
| idparser-002 | Even after neglectSpaceDelimitedCoordinates(), parse(String) and two compact overloads apply a space-delimited coordinate suffix. When the flag is set and invention is off, the atom positions should remain zero unless a coordinate field is supplied explicitly. | [Controls](idcode-parser.md) · local review |
| idparser-003 | The prefix ABCD before SSx gives (−18, −17, 0) for the second carbon. An inline byte record is discovered too late to decode the legacy deltas. The same field at offset zero, at a positive offset and inline should give the same position (0, 0, 1.5). | [Controls](idcode-parser.md) · local review |
| idparser-004 | For a vertical bond the printed raw position is (−1, −1, −1). The relative output also shows a small tilt. The raw position should be (0, 0, 127). A relative bond along z should be printed as (0, 0, 1.5). | [Controls](idcode-parser.md) · local review |
| bondlength-001 | Exact lookup gives −1 for the first entry. Approximate lookup selects row 117 and returns 1.9935 Å. Entry 0 matches ID 131168 exactly. Its estimate is 1.9217 Å with a standard deviation of 0.079447 Å. | [Controls](bond-length-set.md) · local review |
| bondlength-002 | While one reader rebuilds the tables, an exact query for ethane can return −1. For the same input and resource, both readers should see the complete table and return index 4937. | [Controls](bond-length-set.md) · local review |
| ring-001 | A directly constructed RingCollection throws on a new triangle and after a chain is closed. Both paths should find one three-membered ring, as with explicit neighbour preparation. | [Controls](ring-features.md) · local review |
| ring-002 | The shared bond of the five- and seven-membered rings has size zero in small-ring aromaticity mode. The smallest ring containing the bond has five members. The shared bond should remain nonaromatic. | [Controls](ring-features.md) · local review |
| indexed-001 | An unlabelled carbon query is counted once in carbon-13 methane despite explicit mass matching. Charge matching and double-bond matching can also change. The constructor mode should be respected whether or not screening is used. With atomic mass matching enabled, the expected count is zero. | [Controls](indexed-search.md) · local review |
| indexed-002 | After a fresh class load, 512 keys are reported, but requesting key 0 or 511 throws NullPointerException. A valid static lookup should work independently of constructor order. Key 0 has three atoms and key 511 has two. | [Controls](indexed-search.md) · local review |
| indexed-003 | The values 0000000A and 0000000a decode to 10 and 42. Invalid characters such as G are silently accepted. Both spellings of the same hexadecimal digit should decode to 10. Invalid input should return null as for an invalid length. | [Controls](indexed-search.md) · local review |
| indexed-004 | With AllFragFp, an N query fails on NC=O even though the graph search finds one match. A nitrogen query permits extra neighbours unless explicitly restricted. Formamide contains one nitrogen. | [Controls](indexed-search.md) · local review |
| indexed-005 | Cyclohexane with one carbon marked as an exclude group returns zero matches in pentane in both plain and indexed search. Pentane contains the five required carbons with no sixth carbon closing the ring. One overlapping match is expected. | [Controls](indexed-search.md) · local review |
| force-008 | Both formal and partial MMFF charges sum to −0.5 for CC(=O)[S-]. RDKit 2025.09.3 reproduces this result. The total charge should remain −1. With Na+ it should sum to zero. Charge conservation alone does not specify the allocation among atoms. | [Controls](mmff-charge-assignment.md) · local review |
| geometry-001 | At 2⁶⁰ radians subtraction of a full turn makes no progress. Repeated subtraction at 128 turns also leaves a residual. Reduce finite differences in bounded time using the stored full turn, preserving the signs at both half-turn endpoints. | [Controls](molecule-geometry.md) · local review |
| canonizerutil-001 | After reflection, NOSTEREO, BACKBONE and NOSTEREO_TAUTOMER return different IDCodes with assigned tetrahedral parities. The three stereo-free modes should return a single representation without assigned parity. NORMAL and TAUTOMER should distinguish stable enantiomers. | [Controls](canonizer-util.md) · [PR 334](https://github.com/Actelion/openchemlib/pull/334) open |
| tautomer-001 | The labels are 0|0|0 for CC#N and 4|0|0 for C=C=N. The two structures are already enumerated from either input. A triple bond has two π bonds. The four π electrons should be recorded in both representations. | [Controls](canonizer-util.md) · local review |
| tautomer-002 | Ethynol gives two forms, ketene one, and OD-substituted ethynol three. The extra form contains a triple bond to neutral oxygen. Two isotope transfers can lose a D or T, and sulfur can retain an isotope while two extra ordinary hydrogens appear. The direct pair should be found from either starting structure. Every product must retain the H, D and T inventory and valid valences. | [Controls](canonizer-util.md) · local review |
| tautomer-003 | Replacing OH by OD or OT in ethynol adds a product with bond order three at uncharged oxygen. The same problem occurs in OC#N. Only single and double bonds to neutral oxygen are expected. Isotopic substitution should preserve these two bond-order alternatives. | [Controls](canonizer-util.md) · local review |
| oxidation-001 | Preparing cHelperNeighbours as documented still leaves the ring set null. Simple ring helpers can also miss delocalization. Return −2 for methanol carbon and oxygen. Use the same delocalization information as a caller that requested full ring helpers. | [Controls](oxidation-states.md) · local review |
| oxidation-002 | Heavy water is assigned −4 on oxygen. An oxygen search for −4 matches, and one for −2 misses. Both O–D bonds contribute −1 to oxygen. The assignment should be −2 in both ordinary and heavy water. | [Controls](oxidation-states.md) · local review |
| oxidation-003 | The same +1 sign is used for H–H as for O–H. An isolated H atom ignores its charge. Neutral H₂ has zero on each atom. For a free monatomic ion the oxidation state equals its charge. | [Controls](oxidation-states.md) · local review |
| atomfunc-001 | On a phosphate anion, true is returned by the phosphate-specific method even when charge is considered. The general acid predicate returns false. The charged site should be accepted only when charge is ignored. The neutral OH sites should remain available. | [Controls](atom-functions.md) · local review |
| atomfunc-002 | An empty neighbour list passes both amine checks. A labelled hydrogen fails the carbon check, even for a nitrogen bonded to a methyl group. At least one carbon substituent is needed for an amine. A labelled hydrogen should preserve the same functional group. | [Controls](atom-functions.md) · local review |
| atomfunc-003 | The labelled hydrogen appears in the neighbour array. It is rejected as a non-carbon substituent or counted against the coordination limit. The structural basicity heuristic should give the same answer for methylamine and its N-deuterated form. | [Controls](atom-functions.md) · local review |
| atomfunc-004 | The nitrogen and both oxygens of CH₃–O–N=O are flagged as part of a nitro group. One nitro group is reported by the molecule-level count. The methyl group in methyl nitrite is bonded through oxygen. Nitromethane has the methyl group bonded directly to nitrogen. | [Controls](atom-functions.md) · local review |
| atomfunc-005 | The same N/O list gives a negative neighbour count of zero or one depending on which element was used before the list was set. When every allowed element has a property, the property should be reported for the list. A mixed list must still fail a property that only some members have. | [Controls](atom-functions.md) · local review |
| molecule3d-001 | The same clear method is entered repeatedly until StackOverflowError. An empty molecule can be populated again. | [Controls](molecule3d.md) · local review |
| molecule3d-002 | Writing 1, 2, 0 in sequence leaves the count at 3. The last assigned count is used. | [Controls](molecule3d.md) · [PR 330](https://github.com/Actelion/openchemlib/pull/330) open |
| molecule3d-003 | Appending a charged nitrogen-15 with x = 4.5 yields x = 0, mass 0 and charge 0. Coordinates, mass, charge and metadata survive the transfer. | [Controls](molecule3d.md) · local review |
| molecule3d-004 | A triple bond is stored as type 3 with order 0. The type remains 4 and the order remains 3. | [Controls](molecule3d.md) · [PR 331](https://github.com/Actelion/openchemlib/pull/331) open |
| molecule3d-005 | One movable atom is reported after a second is added. Two are reported after both are removed from a counted pair. The count matches the current number of atoms without RIGID. | [Controls](molecule3d.md) · local review |
| molecule3d-006 | Compacting a one-atom default molecule throws. A zero bond capacity also prevents subsequent growth. Live atoms and metadata survive and more atoms or bonds can be added. | [Controls](molecule3d.md) · local review |
| atomedit-001 | After a label is removed from H in a C–H graph, two atoms are still counted. The ordinary terminal hydrogen should be treated as negligible after neighbour preparation. | [Controls](atom-edits.md) · [PR 332](https://github.com/Actelion/openchemlib/pull/332) open |
| atomedit-002 | Setting the label of carbon-13 to C clears its mass and abnormal valence even when the setter reports no change. Only the display label should be removed. | [Controls](atom-edits.md) · [PR 332](https://github.com/Actelion/openchemlib/pull/332) open |
| atomedit-003 | The first insertion of D gives mass zero. The same edit at the same point gives mass two. D and T should have mass numbers 2 and 3 on the first insertion. | [Controls](atom-edits.md) · [PR 332](https://github.com/Actelion/openchemlib/pull/332) open |
| atomedit-004 | After O and F are excluded, allowing N and O matches C and F instead. Only N and O should match. | [Controls](atom-edits.md) · local review |
| atomedit-005 | Carbon-13 methane retains its isotope IDCode after the mass is cleared. The IDCode should match natural-abundance methane. | [Controls](atom-edits.md) · [PR 333](https://github.com/Actelion/openchemlib/pull/333) open |
| canonical-002 | Both copy overloads throw NullPointerException. The atoms and bonds should be copied in canonical order. | [Controls](canonizer-api.md) · local review |
| canonical-003 | The IDCode from the converting Canonizer can differ from a fresh IDCode for the updated molecule. An AND group should be assigned to the correct atom or axis and the IDCode should reflect the conversion. | [Controls](canonizer-api.md) · [PR 328](https://github.com/Actelion/openchemlib/pull/328) open |
| canonical-004 | The first result is returned for different argument values. Each call should encode its requested coordinates and options. | [Controls](canonizer-api.md) · local review |
| canonical-005 | Eight normalized IDs are returned for all 16 configurations on a four-centre symmetric chain. There are six classes after chain reversal and global inversion. | [Controls](canonizer-api.md) · [PR 329](https://github.com/Actelion/openchemlib/pull/329) open |
| canonical-006 | A four-centre chain is assigned eight distinct IDs across all configurations in a single AND group. Six relative classes should remain after accounting for end-for-end traversal and group inversion. | [Controls](canonizer-api.md) · [PR 329](https://github.com/Actelion/openchemlib/pull/329) open |
| hassembly-001 | Five positions are returned for methane. Five H atoms are bonded to carbon, two almost coincident, while the insertion count is zero. Water and ammonia also report zero. Methane needs four distinct hydrogens. The preview, the number of new bonds and the returned count should agree. | [Controls](hydrogen-assembly.md) · local review |
| hassembly-002 | For a diagonal linear molecule the three distances are approximately 0.841, 0.979 and 1.100 Å. The same issue can affect an isolated atom on the auxiliary reference axis. Three equal C–H lengths are required. Rotation about the C–C axis is arbitrary when the other atoms lie exactly on that axis. | [Controls](hydrogen-assembly.md) · local review |
| hassembly-003 | After a failed preview, a valid bulk addition on ethane reports 12 hydrogens and adds none. A valid atom-specific addition reports three and also adds none. The invalid atom should still be rejected. The next valid operation should behave as on a fresh assembler, adding six hydrogens to ethane or three to one carbon. | [Controls](hydrogen-assembly.md) · local review |
| graphedit-001 | An array index error is thrown when destination helpers are built. The selected pair is mapped to atoms 0 and 1. | [Controls](graph-edits.md) · local review |
| graphedit-003 | The S configuration becomes R for an up wedge. Its mirror inverts as well. The same CHBrClF stereoisomer should be retained. | [Controls](graph-edits.md) · local review |
| names-001 | The allyl entry contains the two characters Al. Reading it as an IDCode throws an array bounds exception. An attachment point and three carbons with a terminal double bond are expected. | [Controls](named-groups.md) · local review |
| names-002 | NO2, Nitro, tBu and tButyl are all absent from direct lookup. Each pair should resolve to its own shared structure. | [Controls](named-groups.md) · local review |
| names-003 | An uppercase I in I-PROPYL prevents lookup with a Turkish locale. A concurrent first lookup can also see a partially populated map. A supported chemical name should give the same result regardless of the default locale or calling thread. | [Controls](named-groups.md) · local review |
| stereoedit-001 | Two fluorines have different simple ranks after switching to stereoheterotopic ranks and back. Simple ranks should be equal on both requests. Stereoheterotopic ranks distinguish the fluorines. | [Controls](stereo-edit.md) · local review |
| stereoedit-002 | The bond group getter returns 0 immediately after stripping. Rebuilding helpers hides the retained group. A stripped axis should have no group, reported as −1. | [Controls](stereo-edit.md) · local review |
| stereoedit-003 | Both absolute getters throw NullPointerException on an IDCode decoded without coordinates. Getters should agree with the equivalent decoded drawing and leave the source coordinate-free. | [Controls](stereo-edit.md) · local review |
| stereoedit-004 | After one centre is made absolute the first label is 2 stereo isomers. Recalculation gives two epimers. One fixed centre and one variable centre should be labelled two epimers immediately. | [Controls](stereo-edit.md) · [PR 326](https://github.com/Actelion/openchemlib/pull/326) open |
| graphedit-004 | AND groups 0 and 31 become group 0, with a new background highlight on the copied axis. The two independent groups remain distinct and the highlight is unchanged. | [Controls](graph-esr-merge.md) · [PR 327](https://github.com/Actelion/openchemlib/pull/327) open |
| pdb-006 | For the synthetic C–N and Zn records, the Zn direction is aligned with the second N–H position. Both H positions are retained. Moving Zn onto the first position triggers the usual charge adjustment. The same 36° collision test should be applied to either H. In this example the second position should be removed by the existing charge adjustment. | [Controls](pdb-assembly.md) · local review |
| pdb-007 | With O before Zn the two groups are returned separately and their metal bond is lost. A CONECT record does not repair the split. One ligand should be returned with both atoms and one zero-order metal–ligand bond, as in the opposite serial order. | [Controls](pdb-assembly.md) · local review |
| pdb-008 | When water comes first, one solvent group contains both O and Zn and no bond is built. The reverse order gives a ligand with one metal bond. A group reassigned to zinc should be processed as a ligand regardless of the first atom. Unattached water should remain solvent. | [Controls](pdb-assembly.md) · local review |
| pdb-009 | In the joined result two carbon atoms 1.5 Å apart have no bond and four implicit hydrogens each. The same connection passed as a nonstandard bond survives. The explicit C–C single bond should be retained. Each carbon should have three implicit hydrogens. | [Controls](pdb-assembly.md) · [PR 325](https://github.com/Actelion/openchemlib/pull/325) open |
| pdb-010 | Two link pseudoatoms are included after switching from detached to joined extraction. A fresh joined extraction returns only the two original carbon atoms. The joined atom count should be two regardless of whether a detached view was previously requested. | [Controls](pdb-assembly.md) · [PR 325](https://github.com/Actelion/openchemlib/pull/325) open |
| pdb-011 | Every nonnegative angle below the upper cutoff passes, even zero. A synthetic water site with two 90° angles and one 120° angle is promoted. The deviation from 111° should be less than 15°. Only the 120° pair qualifies in this example. | [Controls](pdb-assembly.md) · local review |
| pdb-012 | The first site has two protein neighbours and the second has none. The first is nevertheless reassigned when the two waters are close enough. The nearby water must itself be a candidate or already qualify. Neither water should be promoted here. | [Controls](pdb-assembly.md) · local review |
| graphedit-005 | A hydrogen converted into a query feature keeps index 1 in a one-atom destination. Retained hydrogen indices can also be swapped. An absent atom maps to −1 and every retained atom maps to its final position. | [Controls](graph-hydrogen-maps.md) · [PR 324](https://github.com/Actelion/openchemlib/pull/324) open |
| tautomer-004 | For two ethanal components, the first expansion produces two alternatives in addition to the input. A warning is also printed for an exact fit. A positive limit should include the input. A warning should be printed only when an additional structure cannot be kept. | [Controls](tautomer-state.md) · local review |
| tautomer-005 | The first and only tautomer is empty after the generic molecule is reused. Edits to the generic result also change later copies. Ethanol should be returned with all three atoms. Mutations of one copy should be independent. | [Controls](tautomer-state.md) · [PR 351](https://github.com/Actelion/openchemlib/pull/351) open |
| arrayutils-001 | Any two int arrays of the same length are reported as equal by contains. Only the same sequence of integers should match. | [Controls](array-utilities.md) · local review |
| arrayutils-002 | Shifting a three-element array by -4 throws. Large positive offsets can overflow as well. Shifts differing by a multiple of the array length are equivalent. | [Controls](array-utilities.md) · local review |
| arrayutils-003 | The maximum of {{-2}, {-3, 7}} is reported as -2. A shorter second row can throw. Include every value. Return zero if no row has any values, consistent with an empty outer array. | [Controls](array-utilities.md) · local review |
| pdb-013 | The warning replaces the split identifiers. The caveat field remains null, even when a CAVEAT record is present. The split identifiers and the caveat should be available independently. | [Controls](pdb-entry.md) · local review |
| pdb-014 | One short record and one extended pair are reported as three ordinary references. The extended getter is null. The ordinary getter should contain one row. The extended getter should retain both labelled rows of the pair in input order. | [Controls](pdb-entry.md) · local review |
| pdb-015 | With a French or German format locale, 03-MAY-23 cannot be parsed and the subsequent identifier is skipped. The English month code should be recognized in all three tested locales. The entry ID should remain 1ABC. | [Controls](pdb-entry.md) · local review |
| pdb-016 | With two operators, all three lists contain only the row for serial 2. Each list should contain rows for serials 1 and 2 in input order so both operators can be reconstructed. | [Controls](pdb-entry.md) · local review |
| pdb-017 | getRemarks dereferences a null map. Formatting calls that method. Missing site, name, synonym and formula maps cause the same problem in their convenience getters. Absent sections should behave like empty maps for ID lists and lookups. A valid entry should be printable. | [Controls](pdb-entry.md) · local review |
| pdb-018 | The reader created by parse(File) remains usable at EOF after a successful call or after a malformed numeric field is rejected. The file overload should release the reader it creates on either exit path. Readers passed directly by a caller should stay open. | [Controls](pdb-entry.md) · local review |
| rotation-001 | A 90-degree rotation of the larger side moves a separate oxygen atom one coordinate unit along z. A torsion change should affect only the component containing the bond. | [Controls](bond-rotation.md) · local review |
| rotation-002 | The second neighbour of oxygen is accessed even when hydrogen is implicit. An O–D or C=N bond can also be chosen as the axis. A rotatable terminal bond needs a single bond and a reference atom on each side. | [Controls](bond-rotation.md) · local review |
| rotation-003 | The terminal reference of hex-3-yne can be atom 3 on the axis through atoms 1 and 4. Atom 5 supplies the outer direction. An axial atom has zero perpendicular projection in the linear limit. | [Controls](bond-rotation.md) · local review |
| rotation-004 | The octahedral fallback gives 45, 135, 315 and 0 degrees. Four equivalent positions should be separated by quarter turns. Each range should span 15 degrees on either side. | [Controls](bond-rotation.md) · local review |
| rotation-005 | Seven atoms on the rotating side are counted against four non-hydrogen atoms for the whole molecule. The score for equal halves should remain 1.0 regardless of ordinary hydrogen representation. | [Controls](bond-rotation.md) · local review |
| functional-001 | 128 occurrences give −128, and 256 give zero, which can be reported as a failed descriptor. The reported count should be the number of occurrences. | [Controls](functional-hierarchy.md) · local review |
| functional-002 | Methanol is labelled as a carbonyl fragment and its group is treated as unrelated to the ethanol group. The dictionary gives CH3-OH and a first shared parent at level one. Similarity must be symmetric. | [Controls](functional-hierarchy.md) · local review |
| force-009 | The same 90° water geometry gives 3.66105 or 120.83546 kcal/mol. A carbon with implicit hydrogens can also bypass validation. Each ordering should give 3.66105 kcal/mol, with fixed indices and returned coordinates in caller order. | [Controls](mmff-inputs.md) · local review |
| force-010 | An angle, two stretches and the coupling are numbered 1, 2, 2, 3. Each row in the report gets a consecutive number, including zero energies. | [Controls](mmff-detail-rows.md) · local review |
| mmcif-001 | One ligand with four atoms is returned for residues numbered 1A and 1B. A template edge can also disappear at residue zero or below. C1 and O1 should be bonded within each residue, regardless of the sign of the author number. | [Controls](mmcif-entry.md) · [PR 323](https://github.com/Actelion/openchemlib/pull/323) open |
| mmcif-002 | An identifier immediately after the data header is lost. A loop in the same position can fail to parse. The first item should be read with or without an intervening comment. | [Controls](mmcif-entry.md) · local review |
| mmcif-003 | A status block with only a status code throws NullPointerException. Leave the date unset and continue reading the entry. | [Controls](mmcif-entry.md) · local review |
| mmcif-004 | Whitespace and entire line boundaries are lost in semicolon text. A hash on its own line truncates the value. Keep embedded line breaks and spaces. Recognize delimiters in their proper context. | [Controls](mmcif-entry.md) · local review |
| mmcif-005 | Uppercase category and field names lose the entry ID. Uppercase loop headers can also lose atom records. Match names without regard to case and preserve the case of values. | [Controls](mmcif-entry.md) · local review |
| mmcif-006 | An absent occupancy, insertion code or B column is read at array index −1. Read the remaining fields with safe defaults for omitted columns. | [Controls](mmcif-entry.md) · local review |
| mmcif-007 | The file descriptor remains open after a normal read and after a parse error. The parser should close files it opens. A reader supplied by the caller should remain open. | [Controls](mmcif-entry.md) · local review |
| force-011 | The last three entries of the water pose become NaN after the first proposal with seed 1024. The input pose remains finite. For zero radius the proposed fix leaves it unchanged. | [Controls](optimization-boundaries.md) · local review |
| force-012 | The state becomes NaN when the tolerance is zero, even from the minimum itself. The minimum x = 0 is retained when no gradient direction remains. | [Controls](optimization-boundaries.md) · local review |
| drawing-001 | An extra quote appears before the label and all coordinates become zero. Font size and style revert to defaults. A label, its coordinates, font and arrow endpoints should survive saving and reopening a drawing. | [Controls](drawing-objects.md) · local review |
| drawing-002 | Lengths can be truncated to zero or reported as NaN for large arrows. A distance of 0.375 horizontally and 0.5 vertically gives a length of 0.625. | [Controls](drawing-objects.md) · local review |
| drawing-003 | At double scale a point 50% beyond the right edge is accepted. The hit box should match the width measured at the display font size. | [Controls](drawing-objects.md) · local review |
| drawing-004 | Protected arrows become deletable when saved for undo and can also be removed directly. A protected arrow should remain protected after a list copy and a click with the Delete tool. | [Controls](drawing-objects.md) · local review |
| drawing-005 | Reading its length throws a NullPointerException. The original length, coordinates and selection and protection flags should survive a round trip. | [Controls](drawing-objects.md) · local review |
| reaction-006 | An existing errout.txt is overwritten. A directory at that path causes a null pointer exception. Classification should leave unrelated files alone and work without write access. | [Controls](reaction-classification.md) · local review |
| reaction-007 | A prior successful result is still returned after an invalid index request or an overused atom map. After a failed classification the result should be null, as on a fresh instance. | [Controls](reaction-classification.md) · local review |
| reaction-008 | A 64-atom unmapped chain throws an array bounds exception before the fragment limit is reached. Allow 64 entries and return the existing fragment limit code above 64. | [Controls](reaction-classification.md) · local review |
| reaction-009 | Changing only the mapping number from 511 to 512 causes an array bounds exception. An equivalent substitution should give the same classification with either label. | [Controls](reaction-classification.md) · local review |
| force-013 | A 330° error is charged for a torsion inside the allowed interval. The distance is zero inside the interval and follows the shorter arc to the nearest boundary outside. | [Controls](harmonic-restraints.md) · local review |
| force-014 | At 90° with a 120° ± 20° target, the first atom has a reported z derivative of zero. The derivative is −50π/18, or about −8.72665 per Å. All four gradients must sum to zero. | [Controls](harmonic-restraints.md) · local review |
| dwar-001 | Writing a molecule with coordinate column −1 throws ArrayIndexOutOfBoundsException. The documented sentinel should store only the canonical structure. | [Controls](dwar-entry.md) · local review |
| dwar-002 | A plain text column throws when queried before any property exists. A lookup with no properties should return null, as it already does once a different column has a property. | [Controls](dwar-entry.md) · local review |
| dwar-003 | The properties section ends with another opening tag. The template should be closed after the last property. | [Controls](dwar-entry.md) · local review |
| dwar-004 | Copying a file ending at the table can throw in writeEnd. A source with no footer should have an empty buffered tail. | [Controls](dwar-entry.md) · local review |
| dwar-005 | Unknown row counts cause allocation errors. An inaccurate count drops or duplicates rows. Structures can be moved after text or indexed beyond the projected width. Return the rows actually read. Keep visible columns in source order, with matching headers, omitting auxiliary fields. | [Controls](dwar-entry.md) · [PR 350](https://github.com/Actelion/openchemlib/pull/350) open |
| dwar-006 | A short row inherits omitted columns, including a previous structure. If a short row is accepted, its missing cells should be empty like explicit trailing tabs. | [Controls](dwar-entry.md) · [PR 350](https://github.com/Actelion/openchemlib/pull/350) open |
| dwar-007 | A reaction can be returned as the molecule IDCode when the reaction column is named Structure. Only an idcode column should be eligible as the primary molecule. | [Controls](dwar-entry.md) · local review |
| dwar-008 | A Reader starting with a Unicode byte order mark is rejected, while a file with the same content is accepted. Allow the same header with either input route. | [Controls](dwar-entry.md) · local review |
| dwar-009 | An invalid header is rejected but the file descriptor remains open, even after close is called. Release files opened by the constructor when initialization fails. | [Controls](dwar-entry.md) · local review |
| dwar-010 | The extracted bytes are correct but their encoded lines disappear from the buffered tail. A master copy can lose the embedded data. When both flags are supplied, the encoded footer and the extracted bytes should both be available. | [Controls](dwar-entry.md) · local review |
| reactionindex-001 | Unchanged dichloromethane is indexed as gaining a C–Cl bond. Removing one chlorine can also be missed. An unchanged structure has no keys. A single lost bond must contribute one deletion. | [Controls](reaction-index.md) · local review |
| reactionindex-002 | One new O–O bond increments CR_ONLY twice. The total should increase by one for each new bond, including pairs without a specific key. | [Controls](reaction-index.md) · local review |
| reactionindex-003 | An index with ten new carbon bonds cannot be read back. A single count can change with the formatting locale. Every generated count through 127 should round trip in exactly one character. | [Controls](reaction-index.md) · local review |
| reactionindex-004 | A quiet indexer starts printing after a second one is created with debugging enabled. Only the indexer created with debugging enabled should print. | [Controls](reaction-index.md) · local review |
| force-015 | The term returns 26491.704789 while direct lookup gives 1.136874. Translation can change energies for virtual terminals. The measured angle and the spline argument must agree in degrees. A translation must preserve the angle. | [Controls](empirical-strain.md) · local review |
| force-016 | The first atom of an internal pair gets zero gradient. With several torsions, only the last contribution survives. Both atoms move, so the pair derivatives must cancel. Derivatives of all terms should add to the starting gradient. | [Controls](empirical-strain.md) · local review |
| depictview-001 | A ten-unit bond remains unchanged when a length of 20.5 is requested. The fixed-point value 5248 represents 20.5 and requires a scale factor of 2.05. | [Controls](depictor-views.md) · local review |
| depictview-002 | An original ten-unit bond switches between 20 and 10 on three identical calls. An unchanged view request should retain the twenty-unit display length. | [Controls](depictor-views.md) · local review |
| depictview-003 | The number is placed at (286, 190) for a bond centered at (300, 200). The center of the two displayed atoms is their midpoint. | [Controls](depictor-views.md) · local review |
| depictview-004 | The same transformation is applied to both sides. Catalysts are left behind. The committed coordinates should preserve the displayed positions of every component. | [Controls](depictor-views.md) · local review |
| depictview-005 | Doubling with offsets (3, −5) twice gives offsets (15, −25). Two applications give offsets (9, −15), as when the argument is a separate copy. | [Controls](depictor-views.md) · local review |
| depictview-006 | Supplying a null background raises NullPointerException. The original delegation accepted null for black foreground or white background. | [Controls](depictor-views.md) · local review |
| binarydecoder-001 | Empty or incomplete input can leave the decoder reading forever. Report the first unexpected end of input and preserve the existing null result for convenience methods on an I/O failure. | [Controls](binary-codec.md) · local review |
| binaryencoder-001 | A full-width negative integer produces a character outside the specified alphabet and can corrupt a partially filled group. Every six-bit symbol should be represented by a character in the range 64–127. The bit pattern of each signed word should be retained. | [Controls](binary-codec.md) · [PR 322](https://github.com/Actelion/openchemlib/pull/322) open |
| transformer-001 | New single, double and triple bonds all have type zero. The preview and the applied product should reflect the specified order. | [Controls](transformations.md) · [PR 320](https://github.com/Actelion/openchemlib/pull/320) open |
| transformer-002 | Changing the product atom order can leave the three-atom chain open. Both orderings should connect the mapped terminal atoms. | [Controls](transformations.md) · [PR 321](https://github.com/Actelion/openchemlib/pull/321) open |
| transformer-003 | The first candidate is rejected for valence and a valid later site is missed. An already bonded pair can be offered for bond creation. Only applicable matches should count, and the first valid site should be retained. | [Controls](transformations.md) · local review |
| transformer-004 | Comparing with null or another type throws. Hash-based lookups can miss equal rules. Return false for unrelated values and use the same ordered map pair for comparison and hashing. | [Controls](transformations.md) · local review |
| force-017 | The reference for set.sdf.1.sdf is looked up as set.ref.1.ref. A directory sets.sdf.refs is changed as well. The full stem and the reference directory are retained. Only the final suffix becomes .ref. | [Controls](mmff-file-search.md) · local review |
| force-018 | Searching for 3 in rows [1, 1) of [3, 3] returns row 1. Empty tables can throw an index exception. No row belongs to an empty range. The documented missing-key result is −1. | [Controls](mmff-file-search.md) · local review |
| markush-001 | A core with R1 and an empty R1 list passes validation before an ArrayIndexOutOfBoundsException is thrown. The documented preflight must reject a missing variation before enumeration starts. | [Controls](markush-enumeration.md) · local review |
| markush-002 | A hydrogen choice is reported to have multiple neighbors even though there is only one. Ordinary H should count as a neighbor of the attachment atom, just as D and T do. | [Controls](markush-enumeration.md) · local review |
| markush-003 | An allowed atom list of nitrogen or oxygen is removed along with atom and bond restrictions. The product should retain restrictions supplied by a selected fragment. | [Controls](markush-enumeration.md) · local review |
| markush-004 | Replacing R1 with methyl on a wedged bond leaves the product center unspecified. Fresh alkene drawings can also lose double-bond geometry. The same configuration as direct substitution should be retained, allowing for changed CIP priorities. | [Controls](markush-enumeration.md) · [PR 319](https://github.com/Actelion/openchemlib/pull/319) open |
| abstractparser-001 | ZIP writes throw ZipException. Reading an existing archive reaches the parser without opening a file entry. Write one named file into the archive and position ZIP input at the first regular file. | [Controls](mol2-entry.md) · local review |
| abstractparser-002 | A Greek name is lost on plain and gzip paths under an ASCII default charset. Saving and loading the same molecule should preserve its name regardless of the platform default. | [Controls](mol2-entry.md) · local review |
| abstractparser-003 | An invalid gzip header leaves the underlying file open. Close the owned input even if the decompressor cannot be constructed. | [Controls](mol2-entry.md) · local review |
| mol2-001 | A point at (1.25, −2.5, 3.75) is written as (1.25, 2.5, −3.75) after import. Reopening a saved structure should recover its orientation in the same coordinate system. | [Controls](mol2-entry.md) · local review |
| mol2-002 | Coordinates written with a comma decimal separator fail to parse. A comma in a charge can silently yield zero. Coordinates and charges should use decimal points regardless of the display locale. | [Controls](mol2-entry.md) · local review |
| mol2-003 | A full-width name and coordinate are written as a single token. A negative charge can also be joined to a long residue name and silently lost. Each exported field must remain separable when its content fills or exceeds the preferred width. | [Controls](mol2-entry.md) · local review |
| mol2-004 | Writing can throw when only neighbor information is present. A fresh benzene can also lose all six aromatic atom labels. Saving the same graph should work regardless of the current helper state and should leave source order intact. | [Controls](mol2-entry.md) · local review |
| mol2-005 | Selecting a range starting after the first record throws. Empty input can also fail, and atom numbers are carried from one record to the next. Skip entire unselected records, return an empty result if none apply and keep atom IDs local to each molecule. | [Controls](mol2-entry.md) · local review |
| mol2-006 | An empty atom line throws, and a comment following a bond section can be interpreted as a bond. Whitespace and comment records should not create atoms or edges. | [Controls](mol2-entry.md) · local review |
| co2-001 | The two oxygens in carbon dioxide are typed as carboxylate oxygens. Their assigned formal charges sum to −1. Use the neutral carbonyl types for two-connected carbon and preserve total formal charge zero. | [Controls](mmff-molecular-lookups.md) · [PR 186](https://github.com/Actelion/openchemlib/pull/186) merged |
| reaction-010 | An empty reaction marked as a fragment stays a fragment when only ordinary molecules are added. Use the stored flag while there are no reactants or products. Otherwise report their current fragment state. | [Controls](reaction-state.md) · local review |
| reaction-011 | Two horizontal bonds separated by two bond lengths request a new layout. Very distant pairs can be missed in reverse order. Only overlap on both axes should count as contact. Apply the five-bond gap test in either direction. | [Controls](reaction-state.md) · local review |
| reaction-012 | A mapping raised from 2 to 6 leaves the maximum at 2. Looking up the reaction center can then throw. The maximum should agree with a fresh copy after edits through either participant. | [Controls](reaction-state.md) · local review |
| reaction-013 | Swapping two substituents at one end can hide an E/Z inversion or flag an unchanged alkene. Mark both alkene carbons for inversion only, independently of atom order. | [Controls](reaction-state.md) · [PR 318](https://github.com/Actelion/openchemlib/pull/318) open |
| reaction-014 | Exchanging one ligand pair can hide an allene inversion or flag a retained configuration. Only an actual inversion should mark the central allene atom. | [Controls](reaction-state.md) · [PR 318](https://github.com/Actelion/openchemlib/pull/318) open |
| docking-004 | Two distinct protein atoms at equal distances produce a single contact even when shortest-only mode is disabled. Both contacts are visible and within the distance cutoff. Both should be present when all contacts are requested. | [Controls](rf-geometry.md) · local review |
| expmap-001 | A rotation of roughly 2 × 10⁻¹⁶ radians is returned as 1.152575 radians when the equivalent negative quaternion is used. Small rotations in the positive representation can disappear entirely. A quaternion and its negative must describe the same spatial rotation. Very small nonzero angles should survive a round trip. | [Controls](rotation-vectors.md) · local review |
| rotationderivatives-001 | After the supplied vector is changed from zero to a quarter turn, the first diagonal derivative is −1.123428. The derivative of cos(z) at π/2 is −1. Using a fresh calculator gives the same analytic result. | [Controls](rotation-vectors.md) · local review |
| docking-005 | The first two values at 0° and 7.5° are 1.5 and 1.0. Both angle and torsion are affected. The lower boundary should retain the first value, 1. At the second center the result should be 2. | [Controls](rf-density.md) · local review |
| docking-006 | The water score equals its positive raw value while the factor holder retains 2.0. The effective multiplier for an unscaled score and uncertainty is 1.0. | [Controls](rf-density.md) · local review |
| bitsettree-001 | Duplicate fingerprints above the bin size cause IndexOutOfBoundsException. All matching rows must remain searchable, even with identical descriptors. | [Controls](fingerprint-tree.md) · local review |
| bitsettree-002 | A one-row limit can return all matching rows in the last leaf. Stop as soon as the requested total is reached, including entries already collected. | [Controls](fingerprint-tree.md) · local review |
| bitsettree-003 | The iterator returns null before the first lookup and after exhaustion. Return the next matching row or throw NoSuchElementException when exhausted. | [Controls](fingerprint-tree.md) · local review |
| bitsettree-004 | A populated tree fails during Java serialization, even though an empty tree can be saved. Round-trip row identifiers and bit values through the object stream. | [Controls](fingerprint-tree.md) · local review |
| bitsettree-005 | A hit confined to the second structure is missed. Empty rows or missing descriptors can prevent construction. Search each supplied descriptor independently with its source row number. Skip absent descriptors. | [Controls](fingerprint-tree.md) · local review |
| bitsettree-006 | An explicitly built node reports all rows contain bits 0 and 1 even if the only row has just bit 0. Check the entire query on the populated child. | [Controls](fingerprint-tree.md) · local review |
| stereobond-001 | The wedge to ordinary H is retained at all four tested helper levels. The same bond to D, T or Br is cleared. After conversion no wedge should be reported for this allene center. | [Controls](stereo-bond-projections.md) · local review |
| stereobond-002 | The recognized projection is rejected for its parallel vertical bonds. The ordinary wedge used on redraw still preserves parity. An explicitly drawn Fischer projection should validate and be recoverable from parity in the same geometry. | [Controls](stereo-bond-projections.md) · local review |
| stereobond-003 | The unknown marker is lost during initial validation. Both endpoints are flagged as problematic after rebuilding helpers. The same unspecified axis should remain valid across helper rebuilds, while an unmarked axis should remain invalid. | [Controls](stereo-bond-projections.md) · [PR 317](https://github.com/Actelion/openchemlib/pull/317) open |
| docking-007 | At zero angle, the reported slope for the carbon height is 1.8 Å per radian. The radius and a central difference both give 1.2 Å per radian. | [Controls](docking-pose-terms.md) · local review |
| docking-008 | Moving the methane carbon by 1.5 Å with 0.5 Å allowed gives zero energy. A spring constant of 50 gives 25. The gradient should point outward beyond the allowed radius. | [Controls](docking-pose-terms.md) · local review |
| ppoint-001 | Connection 17 becomes 0 in the copy. The same loss occurs when a shape is copied. The numeric connection label survives a copy. | [Controls](pharmacophore-vectors.md) · local review |
| ppoint-002 | An aliphatic point becomes an aromatic ring. Its interaction similarity to the original drops to zero. The type and functionality survive an encode/decode cycle. | [Controls](pharmacophore-vectors.md) · local review |
| ppoint-003 | Even an identity rotation returns null. A donor reference then throws when its direction is compared to this value. An identity transform gives the same overlap as the untransformed pair. | [Controls](pharmacophore-vectors.md) · local review |
| ppoint-004 | The center moves with the sequence, while the direction remains on the original axis. Applying steps together gives the same center and vector as applying each step independently. | [Controls](pharmacophore-vectors.md) · local review |
| ppoint-005 | A charge point with no neighbour list can be built and positioned, but encoding, copying and remapping throw. An absent list can be handled like an empty list when iterating over neighbours. | [Controls](pharmacophore-vectors.md) · local review |
| ppoint-006 | A shift of two units is lost at the next transformation. The final x coordinate is 2 instead of 4. Starting at 1 and adding 2 then 1 should give 4, including on a copy. | [Controls](pharmacophore-vectors.md) · local review |
| shape-004 | A volume with one atomic Gaussian throws on copy unless getCOM has been called first. Copying a volume should be independent of whether its center has been requested. | [Controls](pharmacophore-vectors.md) · local review |
| shape-005 | The ring feature for benzene remains after removeRings. Remove the aromatic ring feature while preserving atoms and unrelated points in order. | [Controls](pharmacophore-vectors.md) · local review |
| shape-006 | An axial donor ends up at x = 1 but points toward negative x after orientation. The center and direction should undergo the same rotation about the origin. | [Controls](pharmacophore-vectors.md) · local review |
| shape-007 | Applying the returned transformation to the original coordinates gives different positions from those in the volume. The returned transform should reproduce the actual movement, even when the two sides tie. | [Controls](pharmacophore-vectors.md) · local review |
| mcs-001 | After CCCO and CCO have been matched, the old atom map and score can still be read when CCCO and NNN are compared. A fresh no-match score throws a null pointer exception. A failed search should leave a null mapping and a zero score. A partially matched bond array should have its own score. | [Controls](common-substructure.md) · local review |
| mcs-002 | Butane and cyclopropane give one common bond. Cyclopropane and propane produce a target mask with three selected bonds. Each pair should have two consecutive common single bonds and exactly two bonds marked on both sides. | [Controls](common-substructure.md) · local review |
| mcs-003 | For NN.CCO against FCCO the first bond is marked and the C–O bond is omitted. Only three atom entries are returned. Indices should refer to the fragment provided by the caller, with removed atoms marked as unmatched. | [Controls](common-substructure.md) · local review |
| fragmentlist-001 | Copying a two-word source into one word can leave a listed atom absent from the bit set. Self-copy clears both representations. Keep self-copy unchanged and reject mismatched widths before either representation is changed. | [Controls](fragment-lists.md) · local review |
| fragmentlist-002 | Comparisons with null and unrelated types throw instead of returning false. Return false for both and preserve vector equality for subclasses. | [Controls](fragment-lists.md) · local review |
| fragmentlist-003 | A truncated IDCode causes repeated reads after EOF and unbounded buffer growth. Signal EOF as soon as the delimiter is known to be missing. | [Controls](fragment-lists.md) · local review |
| alignmentshape-007 | At 1.2 radians the returned derivative is 0.0546, while a central difference gives 0.0364. The angular velocity of a rotating atom depends on a unit axis and its perpendicular distance from that axis. | [Controls](flexible-geometry.md) · local review |
| alignmentshape-008 | The y derivative changes from −0.1610 to −1.8045. The relative geometry is unchanged. The derivative should remain −0.1610. | [Controls](flexible-geometry.md) · local review |
| alignmentshape-009 | The six-atom example throws. For two chlorine atoms the added overlap is 50.5048. The six-atom example should return a finite overlap. Two chlorine atoms 1 Å from the volume center should contribute about 35.061. | [Controls](flexible-geometry.md) · local review |
| mcs-004 | For pentan-1-amine and pentan-3-amine the result is three bonds in 24 of 120 bond orders. A separate pair can lose one of two equal maxima. The shared five-carbon path has four bonds. Different branching prevents a full match. | [Controls](mcs-candidate-growth.md) · local review |
| srsearch-001 | A reaction with no products is rejected through the object setter, but the same reaction throws after encoding. Missing sides should give no match through either overload. | [Controls](subreaction.md) · local review |
| srsearch-002 | An empty product molecule on either side of the search causes an exception. An empty reactant molecule gives no match. An empty product molecule should also give no match. | [Controls](subreaction.md) · local review |
| srsearch-003 | A substitution matches when only carbon is mapped on both sides. The hit disappears when the two other target atoms are also mapped. Mapping an extra pair in the target should preserve a query that leaves this pair unspecified. | [Controls](subreaction.md) · local review |
| intarray-001 | Appending to a full zero- or one-slot buffer throws ArrayIndexOutOfBoundsException. Append at the next index and preserve previous values. | [Controls](integer-buffer.md) · local review |
| intarray-002 | Only 20 of the 32 bits in each word are set. Set every bit, including the sign bit. | [Controls](integer-buffer.md) · local review |
| intarray-003 | A no-op resize returns null, losing the reference on assignment. Return the existing array at the requested length. | [Controls](integer-buffer.md) · local review |
| intarray-004 | Arabic digits and a localized sign in a UTF-8 record cause NumberFormatException. Write plain decimal tokens so the reader can recover the signed values. | [Controls](integer-buffer.md) · local review |
| intarray-005 | Equal arrays give different hash codes after insertion and direct edits. Null and unrelated comparisons throw. Use the current occupied prefix for hashCode and return false for unrelated types. | [Controls](integer-buffer.md) · local review |

## Regressions on later revisions

| ID | Failing revisions | Control and follow-up |
| --- | --- | --- |
| cip-003 | fca222ea and 4a80692d | [Explicit H and isotope ranks](explicit-hydrogen-cip.md) pass on the pin. Local review. |
| srsearch-004 | fca222ea and 4a80692d | [Product isotope and charge mode](subreaction.md) passes on the pin. Local review. |
| fraggen-001 | Ethane has zero one-atom results. Reading its one-bond result throws even after generation. Both atom indices and the single bond index should be available regardless of whether an extension was possible. | [Controls](fragment-generators.md) · local review |
| fraggen-002 | Explicit ordinary H on propane produces a third atom pair that cannot be converted to an IDCode and an extra one-bond entry with two selected bits. Ordinary hydrogen is outside the atom and bond domains used for seeds and conversion. Isotope labels must remain in scope. | [Controls](fragment-generators.md) · local review |
| fraggen-003 | The first and second returned lists are the same object, and the complete-result getter can contain only the last root. Each result should remain tied to its root. A complete-result getter should require a complete generation. | [Controls](fragment-generators.md) · local review |
| fraggen-004 | A 62-bond chain yields 58 of 61 pairs after a capacity failure, with the status still false. The capacity exception should be preserved and partial results should fail the existing completion check. | [Controls](fragment-generators.md) · local review |
| conformergen-001 | Changing only torsion 0 or only torsion 16 produces the same key. Just 17 of 34 changes are distinguished on a longer chain. Each rotatable bond needs an independent field. A 34-bond chain should produce 34 distinct keys for 34 different single changes. | [Controls](generator-state.md) · local review |
| conformergen-002 | The potential count remains three and the previous diagnostics and fragment objects remain visible. An earlier terminal flag can also block a new search. A reused generator should report one potential conformation for ethane just like a fresh instance. | [Controls](generator-state.md) · local review |
| conformergen-003 | The next pentane trial repeats the torsion between two fragments after a strain of 7 was supplied. At a tolerance of 6 the known strain should exclude this torsion. A measured strain of 4 should leave the next trial available. | [Controls](generator-state.md) · local review |
| conformergen-004 | With 21 three-way rotors the reported value is 1,870,418,611. The true product is 10,460,353,203. The existing saturation value for out-of-range counts is 2,147,483,647. | [Controls](generator-state.md) · local review |
| bitarray-001 | A deep copy of bits 0 and 127 reports zero bits. After clearing 127 on the original, bit 0 remains present but the count is zero. A copy must retain both bits. Removing one leaves exactly one. The position after the last bit must follow the stored words. | [Controls](fragment-bit-array.md) · local review |
| bitarray-002 | 119 lengths fail with NumberFormatException. Ten digit characters are silently read as shorter lengths. Every value from 0 through 128 should survive the text round trip. | [Controls](fragment-bit-array.md) · local review |
| bitarray-003 | After EOF, another read is attempted even when the input is empty. Truncated input should stop at the first EOF with an IOException. | [Controls](fragment-bit-array.md) · local review |
| rxsearch-001 | A reaction matches when optional fields follow its code. The same query misses the row when only the code is supplied. Optional mapping and coordinates should have no effect on strict identity. | [Controls](reaction-rows.md) · local review |
| rxsearch-002 | With a single reactant and product, different products can give the same query key. A source keyed by the complete stereo-free reaction misses even an identical query. Ignore stereo, retain participant identities, direction and multiplicity. | [Controls](reaction-rows.md) · local review |
| rxsearch-003 | Without a product fingerprint a new carbonyl group is missed. If only the reactant fingerprint is missing an unchanged carbonyl can be counted as new. A missing optional fingerprint should leave the substructure count to the graph search. | [Controls](reaction-rows.md) · local review |
| rigidfragment-001 | At energies of 0 and 1.36 kcal/mol the conformer at 0 receives 9.09% of the population. The stated energy scale gives a tenfold preference for the lower energy, or 90.91%. | [Controls](rigid-fragment-state.md) · local review |
| rigidfragment-002 | In the two-worker example no first-fragment calls were observed for four queued records. The precise number depends on thread scheduling. All four records should have been processed before the first cache file was written. | [Controls](rigid-fragment-state.md) · local review |
| rigidfragment-003 | The same one-entry cache loads once but stays empty after clear and reload. Missing files cannot be retried by name. Loading after clear should restore the entry. A failed read should leave a later retry possible. | [Controls](rigid-fragment-state.md) · local review |
| sd-004 | The molfile can be reduced to just M  END. The title can be reported as an extra field. Keep the first three molfile lines and start field recognition after them. | [Controls](sd-writer.md) · local review |
| sd-005 | Reading only ID returns two lines where reading both fields returns just the ID. Field discovery can also invent a column. Selecting fewer columns must not change the value of a retained column. | [Controls](sd-writer.md) · [PR 316](https://github.com/Actelion/openchemlib/pull/316) open |
| molfile-003 | Two independent allene axes return as one AND group. An ungrouped V3000 single-bond CFG=2 can be read as absolute at an allene or linked to STERAC1 at an ordinary center. The two axes are independently racemic. A relationship between their configurations must not be introduced. An explicit collection should still take precedence. | [Controls](reaction-allenes.md) · local review |
| reactor-001 | An empty match list leads to an access at index zero. When only one input of a pair has been supplied, the missing match list is also dereferenced. All three getters should return empty arrays until there is a complete set of usable matches. | [Controls](reactor.md) · local review |
| reactor-002 | Label 1 on the terminal methyl of butan-2-ol moves oxidation to the end of the chain. Label 2 can even leave a three-membered ring without oxygen. Only the carbon bonded to the hydroxyl group should be oxidized, independent of old map labels. | [Controls](reactor.md) · [PR 348](https://github.com/Actelion/openchemlib/pull/348) open |
| reactor-003 | With chloride before the organic fragment, the untouched second center is assigned to a racemic group. The reacting center remains absolute. Only the carbon where bromine was replaced should receive the racemization hint. | [Controls](reactor.md) · [PR 348](https://github.com/Actelion/openchemlib/pull/348) open |
| reactor-004 | With a zero limit, product and ID code arrays contain null rows. The mapped reaction array may contain one reaction followed by nulls. Return empty arrays for a zero maximum and reject negative maxima explicitly. | [Controls](reactor.md) · local review |
| reactor-006 | Atoms on a detached fragment keep positive reactant map numbers after the fragment has been removed from the products. Every positive reactant map should have a product counterpart. Atoms with no counterpart should have map number zero. | [Controls](reactor.md) · [PR 349](https://github.com/Actelion/openchemlib/pull/349) open |
| racemate-001 | After a warm request the absolute ID and chiral flag survive. After forcing two conversions every previously grouped center may invert independently. The two enantiomers are meant to be present together. Applying that operation twice should leave the same pair. | [Controls](racemate-state.md) · [PR 315](https://github.com/Actelion/openchemlib/pull/315) open |
| reaction-015 | Valid mappings on fresh molecules, copied reactions and generated mapped reactions can be missed. An extra unpaired atom can also go unnoticed after an edit. The same answer should be obtained before and after preparing neighbour arrays. | [Controls](mapping-readiness.md) · local review |
| subgraph-001 | The middle of three carbon groups is treated as an endpoint. Its weight is mandatory. The centre links two different groups and should have normal weight. | [Controls](subgraphs.md) · local review |
| subgraph-002 | The array [1,1,3] is accepted for a fragment containing atoms 1,2,3. A missing atom should prevent a match. Permutations should still match. | [Controls](subgraphs.md) · local review |
| subgraph-003 | A newly constructed equal fragment can be missing from a HashSet lookup. Equal fragments must have equal hashes regardless of insertion order. | [Controls](subgraphs.md) · local review |
| conformergen-005 | When 90° is requested from trans butane, the stored value is 90° but the geometry measures −89°. The Cartesian geometry and recorded torsion should both give 90°. | [Controls](fragment-geometry.md) · local review |
| rigidfragment-004 | An atom bearing D and T can be inverted. Both the signed volume and the 3D IDCode disagree with the input in 108 of 432 checks per build. The same requested configuration should be retained with or without a cache. | [Controls](fragment-geometry.md) · [PR 314](https://github.com/Actelion/openchemlib/pull/314) open |
| disthist-001 | With 49 observations at bin 2, one at 4 and 49 at 10 the median bin is reported as 2 and the range median as 6. Observation 50 is in bin 4. Both results should be 4. | [Controls](distance-bins.md) · local review |
| disthist-002 | Weights 0.25 and 0.75 give two negative bytes. Scaling integer counts past the int range also changes the proportions. Proportions of one to three should give 25 and 75. | [Controls](distance-bins.md) · local review |
| disthist-003 | Both selectors throw ArrayIndexOutOfBoundsException for a single eligible pair in bin zero. The only eligible pair should be returned with the original histogram. | [Controls](distance-bins.md) · local review |
| canonical-007 | Inverting just the atom leaves the ID unchanged. Inverting both members gives a different ID. Even a single racemic biaryl gives two IDs. A joint reversal preserves the pair. Reversing only one member of the pair gives a different relative configuration. | [Controls](bond-axis-identity.md) · [PR 313](https://github.com/Actelion/openchemlib/pull/313) open |
| selforganizer-001 | Negative torsions are penalized regardless of the requested handedness. A torsion with the requested sign should have no axial penalty. | [Controls](self-organization.md) · local review |
| selforganizer-002 | After a collision, a repeated calculation can still use the strain from before the terminal atoms were moved. The returned strain should agree with a fresh calculation on the current coordinates using the enabled rules. | [Controls](self-organization.md) · local review |
| selforganizer-003 | The same deviations along x and y give total strains of 2.5 and 0.25. The score should be unchanged by a rigid rotation. | [Controls](self-organization.md) · local review |
| ppnode-001 | An oxygen-only node reports no heteroatom after copying. Overwriting an oxygen node with carbon leaves the old flag set. The copied flag should agree with the interaction records immediately after copying a realized node. | [Controls](point-node.md) · local review |
| ppnode-002 | Copying a node onto itself zeros the interaction records and discards the original atom indices. Self-copy should preserve the records and their atom assignments. | [Controls](point-node.md) · local review |
| ppnode-003 | Visualization metadata survives an object stream round trip, but the node returns with zero interaction types and the default mode. Interaction records, mode and heteroatom state should survive with the visualization metadata. | [Controls](point-node.md) · local review |
| ppnode-004 | Nodes with identical interaction IDs and different frequencies compare equal but can both be retained by a HashSet. Comparing with null or an unrelated type throws. Equal nodes should have the same hash. Comparisons with null or another type should return false. | [Controls](point-node.md) · local review |
| ppnode-005 | With 255 carbon interactions and one oxygen, the carbon fraction is negative infinity. A 256th occurrence wraps the count to zero. The fraction should be 255/256. Every representable count should survive text and packed round trips. | [Controls](point-node.md) · local review |
| ppnode-006 | After 128 distinct types have been added the count is −128 and realization throws NegativeArraySizeException. An unrepresentable extra type should be rejected while the first 127 remain available. | [Controls](point-node.md) · local review |
| ppnode-007 | An ID of −1 is silently stored as 16777215. Other negatives can collide with valid IDs. Negative values should be rejected before an unsigned three-byte record is written. | [Controls](point-node.md) · local review |
| ppnode-008 | After setCoordinatesNull, both complete coordinate setters, node copying and string formatting throw NullPointerException. The absence of a position should survive copying and a new position should be assignable. | [Controls](point-node.md) · local review |
| matrix-003 | The byte grid constructor throws ArrayStoreException for a rectangular input. Signed bytes should be widened to doubles as in the one-dimensional constructor. | [Controls](matrix-storage.md) · local review |
| matrix-004 | Extracting the column -2, -1, 0, 1 returns -1, 0, 0, 1. Exact integer entries should survive a round trip. | [Controls](matrix-storage.md) · local review |
| matrix-005 | An extra entry is ignored and a shorter matching prefix raises an array bounds exception. Both mismatched lengths should return false. | [Controls](matrix-storage.md) · local review |
| matrix-006 | NaN and 1 compare equal in both approximate operations, even at zero tolerance. The comparison should fail for a NaN operand, consistent with exact comparison. | [Controls](matrix-storage.md) · local review |
| extfunc-001 | The dummy ends up on nitrogen. The removed bond was attached to carbon. | [Controls](extended-graph-functions.md) · [PR 312](https://github.com/Actelion/openchemlib/pull/312) open |
| extfunc-002 | The second end is missed. Either carbon can be matched to the marked carbon. | [Controls](extended-graph-functions.md) · local review |
| extfunc-003 | True can be returned when the first carbon lies between two oxygens. The carbon–carbon bond elsewhere in the ring should give false in either order. | [Controls](extended-graph-functions.md) · local review |
| extfunc-004 | The nitrogen example is missed and a boron control is flagged. The uncharged nitrogen with a total bond order of five should be flagged. | [Controls](extended-graph-functions.md) · local review |
| selforganizer-004 | At 3 Å the two orders give 2.823175 and 2.733734. Both orders should have the same repulsion. | [Controls](distance-rules.md) · local review |
| selforganizer-005 | One order gives the required 3.54 Å. The other only reaches 2.77 Å from 2 Å. Both orders should move the selected endpoints and keep the off-path branch attached. | [Controls](distance-rules.md) · local review |
| selforganizer-006 | The repulsion term is NaN, the accumulated strain is zero and the correction returns true despite invalid coordinates. The singular repulsion should remain visible. Without a direction the correction should leave coordinates unchanged. | [Controls](distance-rules.md) · local review |
| extfunc-005 | A terminal N is required even for an isocyanide. The other end of the triple bond may be nitrogen. A carbon–nitrogen triple bond should be required, with the terminal carbon arrangement accepted for an isocyanide. | [Controls](extended-group-functions.md) · local review |
| extfunc-006 | The current test requires zero pi bonds and looks for two carbon neighbors, one with a double bond. A carbon with a double bond to oxygen and a single bond to another oxygen should be recognized. | [Controls](extended-group-functions.md) · local review |
| extfunc-007 | The oxygen of a carbonyl can pass the test for a single neighbor. A double bond to carbon cannot be the single C–O bond of an alcohol. | [Controls](extended-group-functions.md) · local review |
| extfunc-008 | The result is identical to the aromatic heteroatom count. A methine site with two methyl groups should be counted. | [Controls](extended-group-functions.md) · local review |
| extfunc-009 | The aromatic and nonaromatic ring examples give the same count. Only nonaromatic ring atoms of the requested element should be included. | [Controls](extended-group-functions.md) · local review |
| compoundfile-001 | A valid file called batch.1.sdf is recognized as SD but cannot be opened by the helper. The reader remains null. Selection should follow the recognized final extension, including joint extensions. | [Controls](compound-files.md) · local review |
| compoundfile-002 | The contents of a same-named file in the working directory are returned. Even when the right file is opened only its first compound is kept. Load all compounds from the selected path, in order, for structures, IDCodes and IDCodes with names. | [Controls](compound-files.md) · local review |
| compoundfile-003 | Removing the recognized extension of a compressed SD file leaves .sdf in the path. Removing the extension should retain the path and stem, matching the basename produced by removePathAndExtension. | [Controls](compound-files.md) · local review |
| compoundfile-004 | The suffix list for zipped SD and gzipped PDB or mmCIF types is empty. The protein group is missing three compressed extensions. All requested type bits should be scanned, including the upper three. | [Controls](compound-files.md) · local review |
| compoundfile-005 | Compressed PDB and mmCIF files are missed when only some protein types are requested. A requested compressed type should be included independently of the other protein flags. | [Controls](compound-files.md) · local review |
| compoundfile-006 | A filter created with .mol rejects an ordinary MOL file. The same happens with joint suffixes. The optional period should be ignored as documented for the constructors and addExtension. | [Controls](compound-files.md) · local review |
| compoundfile-007 | A default filter rejects ordinary files and throws while building its description. The directory-only filter also throws on display. Dot-prefixed files with recognized suffixes are accepted. The default filter should accept ordinary files as documented. Directory-only filters should retain their restriction. Dot-prefixed files should be ignored. | [Controls](compound-files.md) · local review |
| compoundfile-008 | Appending a label after the first display leaves the original description visible. Each appended label should be reflected on the next read. | [Controls](compound-files.md) · local review |
| compoundfile-009 | Under the Turkish locale uppercase CIF, GIF and ZIP suffixes fail case-insensitive lookup. Both SD constructors miss ZIP input. ASCII format identifiers should have the same meaning across locales. | [Controls](compound-files.md) · local review |
| matrix-007 | The final column is returned even when the row minimum is in the middle. The first occurrence of the minimum and the corresponding value should be returned. | [Controls](matrix-statistics.md) · local review |
| polygon-001 | The first point added to a zero-capacity polygon throws ArrayIndexOutOfBoundsException. An initially empty polygon should accept a first point, then grow normally. | [Controls](generic-geometry.md) · local review |
| interaction-004 | Methanesulfonic acid changes from SO3 to SO2. The PO3 label disappears from methylphosphonic acid. The same group should be assigned for implicit and explicit ordinary hydrogen. | [Controls](interaction-statistics.md) · local review |
| interaction-005 | A fresh methanol molecule retains an unassigned oxygen type. With only neighbour helpers an aromaticity check throws. The same types should be assigned as after ring helpers have been requested. | [Controls](interaction-statistics.md) · local review |
| interaction-006 | For 0, 1, 0 and λ = 0.005 the fitted peak is 1.141521. The endpoint second derivatives are 0 and −17.171161. With a natural boundary at both ends the peak is 0.957845 and both endpoint curvatures vanish. | [Controls](spline-boundaries.md) · local review |
| interaction-007 | For three equally weighted points the reported residual is 0.095898. The squared errors sum to 0.138814. The diagnostic should include the error at every input with positive sigma. | [Controls](spline-boundaries.md) · local review |
| intvec-001 | Only the lowest 20 bits of each 32-bit word are set. Existing upper bits are cleared. All 32 positions should be set in every word. | [Controls](int-words.md) · local review |
| intvec-002 | An underflow in the last byte can overwrite all three neighboring results. Only the low eight bits of a value belong in the selected byte. | [Controls](int-words.md) · local review |
| intvec-003 | Incrementing 255 can set the low bit of an adjacent byte. An increment should affect only the selected byte. Its value should still wrap to zero. | [Controls](int-words.md) · local review |
| intvec-004 | After copying, reducing or resizing, an equal fresh vector can receive a different hash and occupy another set entry. The hash of a changed vector should agree with its current words. | [Controls](int-words.md) · local review |
| intvec-005 | With a shared prefix, the shorter vector compares equal to the longer one. In reverse order an array exception is thrown. The first unequal word determines order. A shorter matching prefix should sort first. | [Controls](int-words.md) · local review |
| intvec-006 | Comparing with null or a different type throws an exception. Both comparisons should return false under the Java equality contract. | [Controls](int-words.md) · local review |
| intvec-007 | Passing false still compresses zero and one into bits and rejects ordinary integer values. With binary disabled the input words should be copied as in the single-argument constructor. | [Controls](int-words.md) · local review |
| intvec-008 | An empty final vector is dropped when the dense file is read back. Zero-word records should round-trip like empty records between nonempty vectors. | [Controls](int-words.md) · [PR 347](https://github.com/Actelion/openchemlib/pull/347) open |
| intvec-009 | Arabic digits emitted into the serialized payload cannot be parsed from UTF-8 by IntVec.read. Serialized data should use the same decimal digits as the length and hash fields regardless of display locale. | [Controls](int-words.md) · [PR 347](https://github.com/Actelion/openchemlib/pull/347) open |
| arraycalc-001 | The same Gini coefficient is returned for equal incomes and for a sample where all income is held by one person. For the sample [0, 0, 0, 4] the population coefficient is 0.75. | [Controls](array-calculations.md) · local review |
| arraycalc-002 | An integer median can be outside the sample range even when both values are the same. Equal integer endpoints must have that same median. | [Controls](array-calculations.md) · local review |
| arraycalc-003 | An infinite median is returned for two equal finite doubles near the upper limit. The median of two copies of the same finite number should be finite and equal to it. | [Controls](array-calculations.md) · local review |
| arraycalc-004 | Two identical arrays can be left in the list when the last array has a different length. Retain one copy of each distinct ordered array. | [Controls](array-calculations.md) · local review |
| arraycalc-005 | An array can be removed as a duplicate of a proper subset. Reversing the input order can change the result. Remove only permutations with identical multiplicities. | [Controls](array-calculations.md) · local review |
| arraycalc-006 | An overlap is reported even when the first array is empty. An empty input cannot share any element with another array. | [Controls](array-calculations.md) · local review |
| intvec-010 | A vector containing 65536 has zero norm. Its distance to the zero vector is also returned as zero. The norm and distance should both equal 65536 and the squared distance should be 4294967296. | [Controls](int-scores.md) · local review |
| intvec-011 | Doubling both positive one-component vectors can change their similarity from 2/3 to −2/3. Common positive rescaling should preserve the count Tanimoto ratio. | [Controls](int-scores.md) · local review |
| intvec-012 | Opposite unit vectors yield NaN. A vector of length five has a self-cosine of 0.2. Opposite unit directions have cosine −1. A nonzero vector has cosine 1 with itself. | [Controls](int-scores.md) · local review |
| intvec-013 | The span from Integer.MIN_VALUE to Integer.MAX_VALUE is treated as one. A negative cubic distance can also be returned. Absolute differences should be nonnegative and cover the entire signed int range. | [Controls](int-scores.md) · local review |
| intvec-014 | The dot product of packed counts 255 and 1 is −1 in the high byte and 255 in the low byte. Inverse Tanimoto can exceed 1. A simultaneous permutation of byte positions should preserve the product and inverse Tanimoto score. | [Controls](int-scores.md) · local review |
| intvec-015 | One query count against 255 base counts can give a deficit of 2 in the highest byte. The query is covered by the base, so its deficit is zero regardless of byte position. | [Controls](int-scores.md) · local review |
| intvec-016 | One missing bit out of four scores 1/6 when the bits are split between two words. A zero query word makes the score NaN. The documented ratio is total missing bits divided by total query bits, which is 1/4 here. | [Controls](int-scores.md) · local review |
| intvec-017 | After 2²⁴ shared counts, 64 additional counts in only one operand are lost. Moving those counts to the front changes the result. Both orders should give the same ratio of summed minima to summed maxima. | [Controls](int-scores.md) · local review |
| moledit-001 | A saturated ring reports success with just one atom. An aromatic ring can throw an array index exception. The supplied bond length should set the scale without changing the number of vertices. | [Controls](graph-construction.md) · [PR 346](https://github.com/Actelion/openchemlib/pull/346) open |
| moledit-002 | The shared edge and its two neighbors are all double bonds. The resulting composition is C6H4. The original double bond needs single bonds on either side. Three double bonds give C6H6. | [Controls](graph-construction.md) · [PR 346](https://github.com/Actelion/openchemlib/pull/346) open |
| moledit-003 | The bond being classified also satisfies the neighboring multiple bond check. An amide-type bond requires another relevant neighbor. An isolated imine, nitrile or nitrogen molecule does not have one. | [Controls](graph-construction.md) · local review |
| force-019 | At 90°, one H–C–C–H interaction contributes −1.087 kcal/mol and a detail row. The filtered interaction should contribute zero and no row. | [Controls](mmff-constraint-geometry.md) · local review |
| force-020 | The atoms field for both rows reads all. The constrained atom should be identified by its zero-based index. | [Controls](mmff-constraint-geometry.md) · local review |
| arraycalc-007 | A negative index is used when a three-element array is shifted by −4. Rotations by −4 and −1 must agree on a three-element array. | [Controls](array-text.md) · local review |
| arraycalc-008 | The second column is printed at different positions when the minimum integer is in the first column. The second values should end at the same horizontal position. | [Controls](array-text.md) · local review |
| arraycalc-009 | With an empty first row, no values in later rows are set. Each existing element should be set to the supplied value. | [Controls](array-text.md) · local review |
| arraycalc-010 | The last value is omitted when a longer row is printed after a shorter one. Both entries in the second row should be retained. | [Controls](array-text.md) · local review |
| arraycalc-011 | An extra null is added when the second list has fewer elements than the first. Each list should be converted to an array of the same length. | [Controls](array-text.md) · local review |
| arraycalc-012 | For a nonempty list and a width of zero, newlines are appended until memory is exhausted. Invalid widths should be rejected before formatting starts. | [Controls](array-text.md) · local review |
| moledit-004 | The same N/O list with a single bond to fluorine gives 3 when drawn over C and 1 when drawn over O. Two valences are left for nitrogen and one for oxygen. The greater value, 2, should be returned. | [Controls](atom-list-valence.md) · local review |
| sar-001 | Formamide entered as NC=O and O=CN is assigned to two scaffolds. Conversely NC=O and CN=O are grouped together. Formamide is unchanged by reordering. For the N–C core, a double bond leaving carbon should be distinguished from one leaving nitrogen. | [Controls](scaffold-partition.md) · local review |
| bytevec-001 | A byte with only its top bit set is counted as 25 bits. Bitwise Tanimoto can therefore put extra weight on the highest bit. Only the eight positions in each byte should contribute to the population, intersection and union. | [Controls](byte-vector.md) · local review |
| bytevec-002 | A negative byte takes 32 positions in both binary strings. Positive bytes take eight. The binary representation should have a fixed eight positions per byte. | [Controls](byte-vector.md) · local review |
| bytevec-003 | Vectors with identical bytes may compare unequal after indexed updates, appending text, construction by size or int array, or edits through a returned array. Equal content should compare equal and have the same hash regardless of construction history. | [Controls](byte-vector.md) · local review |
| bytevec-004 | Comparing a ByteVec with null throws NullPointerException. A foreign type triggers ClassCastException. These comparisons should return false under the Java equality contract. | [Controls](byte-vector.md) · local review |
| bytevec-005 | UTF-8 bytes are converted to individual characters. The input text changes, and default charsets with limited repertoires can lose characters before decoding. Text passed to the constructor and append should be recoverable through toStringString. | [Controls](byte-vector.md) · local review |
| bytevec-006 | With seed 0 the interval from 2 to 6 produces 10. A span of 255 is treated as a negative bound. A draw should be at least the minimum and below the maximum. Every nonempty interval between signed byte bounds should be supported. | [Controls](byte-vector.md) · local review |
| docking-009 | The same pose and score are returned when the MCS reference is moved by 2 Å. The alignment should follow the supplied pose while the binding site stays fixed. | [Controls](docking-reference.md) · local review |
| docking-010 | Bond 2 is selected as a constraint for ethane when butane is used as the reference. Ethane has only bond 0. Only bonds from the matched substructure in the candidate should be constrained. | [Controls](docking-reference.md) · local review |
| docking-011 | An IndexOutOfBoundsException is thrown for a C–O chain docked against a butane MCS reference. A DockingFailedException should be returned to the caller for this failed alignment. | [Controls](docking-reference.md) · local review |
| conformerset-002 | With the same seed and limit, one propanamide conformer is retained in SMILES order and six in canonical order. For butane the stored torsion can be near 0° for a 180° geometry. The descriptor should use the atoms of the generated conformer. Reordering a graph should leave the distinct torsions in this example unchanged. | [Controls](conformer-index.md) · local review |
| docking-013 | A stretched chlorine bond is reported with zero strain until getScore() is called. The same strain of about 11.122 should be reported before and after scoring. | [Controls](docking-strain.md) · local review |
| docking-012 | The probe near the vacancy scores 0. The probe near an extra site scores −6. The first probe should score −6 and the second 0. | [Controls](metal-coordination.md) · local review |
| rdfile-001 | A bare $MFMT header throws before the molfile is read. Inline identifiers are cut into the wrong field or skipped. An embedded molfile or reaction can be read on its own or with an internal or external registry number. | [Controls](rd-isotopes.md) · local review |
| rdfile-002 | The external identifier and fields of a second record are assigned to the preceding record. An external registry number starts its own molecule or reaction record. | [Controls](rd-isotopes.md) · local review |
| rdfile-003 | When the record type changes, the next record is consumed and its fields are appended to the previous one. One record is consumed per call, leaving the next identifier available for lookahead. | [Controls](rd-isotopes.md) · local review |
| rdfile-004 | Field discovery stops when a record is identified by a registry number without an embedded structure. Fields from that record and later records within the scan limit are included. | [Controls](rd-isotopes.md) · local review |
| rdfile-005 | For a 1,025-record file, getRowCount() reports 1,024 after scanning the field names even though another record is available. The documented unknown value is returned until the file has been read to the end. | [Controls](rd-isotopes.md) · local review |
| rdfile-006 | Text after the first physical line of a data field is discarded. A continuation marker is returned as part of the value. Line breaks are kept in text unless a plus in column 81 joins two physical lines. | [Controls](rd-isotopes.md) · local review |
| rdfile-007 | After an I/O failure during header initialization, hasNext() returns true and both record readers throw NullPointerException. The unopened parser should indicate that no record is available. The supplied reader should remain available to its owner. | [Controls](rd-isotopes.md) · local review |
| histogram-001 | Two of the four input values are lost when negative endpoints are used in a histogram. All four samples must be counted when the range is taken from the data. | [Controls](histogram.md) · local review |
| histogram-002 | The previous sample count is included in getSumY() after initialize() has been called again. The total should equal the sum of the current frequencies. | [Controls](histogram.md) · local review |
| histogram-003 | The first bin is counted when the requested range ends just before the histogram begins. The range does not intersect any bin, so the total should be zero. | [Controls](histogram.md) · local review |
| histogram-004 | For four bins spanning about eight units, a width of about half a unit is returned by getBinWidth(). The width times the number of bins should cover the stored range. | [Controls](histogram.md) · local review |
| histogram-005 | Three samples are counted by Histogram, but four are reported in its frequency matrix. The matrix frequency row should contain the counts reported by the histogram. | [Controls](histogram.md) · local review |
| histogram-006 | A runtime exception is thrown by the double overload at a supplied upper edge. The float overload skips that value. The same half-open interval should be used for all overloads. | [Controls](histogram.md) · local review |
| histogram-007 | An index of 9 is returned for a value inside a histogram with nine bins. Counting that value then fails. The last legal index is 8. | [Controls](histogram.md) · local review |
| structurecalc-001 | The first call finds no pair and changes atom order. The second finds one pair. Both calls should find the same contact at input indices 2 and 0. | [Controls](structure-calculator.md) · local review |
| structurecalc-002 | The path from 0 to 2 in propane is empty. Some short rings also omit intervening atoms. All three carbons and both bonds should remain. | [Controls](structure-calculator.md) · local review |
| structurecalc-003 | getConnAtoms throws NullPointerException before any rows are printed. All nine bond labels and 81 matrix entries should be printed. | [Controls](structure-calculator.md) · local review |
| structurecalc-004 | The returned chain is [0, 1, 2, 1] and the selected center is atom 2. The chain should contain each atom once and the center should be atom 1. | [Controls](structure-calculator.md) · local review |
| structurecalc-005 | The third carbon is lost. Oxygen remains at index 2 and only one carbon–carbon bond survives. The chain, both bonds and all three carbon identities should be retained. | [Controls](structure-calculator.md) · [PR 310](https://github.com/Actelion/openchemlib/pull/310) open |
| extfunc-010 | The two enantiomers of CHBrClF are both returned without a specified center. The Z and unspecified forms of but-2-ene can both be returned as E. The stereochemistry of the selected component should be preserved. | [Controls](extended-selection.md) · [PR 311](https://github.com/Actelion/openchemlib/pull/311) open |
| extfunc-011 | Both removal methods and the coloring helpers can use -1 as a target atom index. Only atoms present in the target match should be removed or colored. A query containing only absent exclude groups has no atoms to remove. | [Controls](extended-selection.md) · local review |
| extfunc-012 | Methanol is printed with a Fluor neighbor. Sulfur in a neighboring position can be printed as Chlorine. Neighbor codes should be read as the simple classes used by the charge-aware cLogP atom type. | [Controls](extended-selection.md) · local review |
| moldisthist-001 | Copying a descriptor onto itself replaces all compact interaction records with empty nodes. The visualization loses its node list, weights and mandatory markers. A descriptor should remain intact when used as both source and destination. | [Controls](histogram-graphs.md) · local review |
| moldisthist-002 | Node-to-atom mappings disappear on a new copy. A reused destination keeps its previous mapping. An independent copy should have the same original atom indices in node order, or no mapping if the source has none. | [Controls](histogram-graphs.md) · local review |
| moldisthist-003 | An acceptor, a donor, charged points and an aromatic ring all pass isAliphatic in hard mode. The dedicated LIPO identifier should pass. Other hard point types should fail this check. | [Controls](histogram-graphs.md) · local review |
| moldisthist-004 | The histogram and weight follow the moved point. Its mandatory marker and any stored conformer distances stay in their former positions. The same point should remain mandatory and each distance should remain associated with the same pair after a swap or canonical ordering. | [Controls](histogram-graphs.md) · local review |
| moldisthist-005 | Two equal descriptors occupy two entries in a HashSet when interaction frequencies or visualization details differ. Comparing either class with null throws. Equal graphs need identical hash codes. The existing equality rules compare ordered interaction IDs and distance bins. Null should compare unequal. | [Controls](histogram-graphs.md) · local review |
| moldisthist-006 | An interaction mismatch at the second or third point raises an array bounds error while the intended diagnostic is being built. The mismatch should be reported with its point index before any histogram is overwritten. | [Controls](histogram-graphs.md) · local review |
| moldisthist-007 | Converting an already finalized visualization to a compact descriptor silently restores the source weights to 1. A custom weight should remain on the original query point after compact conversion. The compact object still reports unit weights. | [Controls](histogram-graphs.md) · local review |
| moldisthist-008 | A reused target can keep an unrelated molecule, interaction mode and distance tables. A fresh copy omits the stored tables. A full copy should describe the same points in the same mode and carry independent distance matrices. Absent optional data should clear old values. | [Controls](histogram-graphs.md) · local review |
| moldisthist-009 | For Na+ followed by C–O–N, the C and O points return an O–N bond. Placing the ion after the chain returns C–O. Removing an unrelated isolated atom must leave the chemical identity of the selected atoms intact irrespective of input order. | [Controls](histogram-graphs.md) · local review |
| statistics-001 | For a sample of two negative values, both are reported outside the automatically chosen bounds. Both values should be included. A mean should still be available when the sample range is very small. | [Controls](summary-statistics.md) · local review |
| statistics-002 | When the same sample is evaluated twice, a single value below the lower bound is counted twice. Repeated calls with the same inputs should give the same count. | [Controls](summary-statistics.md) · local review |
| statistics-003 | After an integer histogram has been calculated for 1, 2 and 3, zero is returned for both extrema. The minimum and maximum of the observations should be returned. | [Controls](summary-statistics.md) · local review |
| statistics-004 | For three negative integers, each result is shifted by one when the integer getters are used. An exactly representable integer should be preserved. | [Controls](summary-statistics.md) · local review |
| statistics-005 | An ArrayIndexOutOfBoundsException is thrown when the last percentile is requested with getQuartile(1.0). The maximum should be returned at the upper endpoint of the closed interval. | [Controls](summary-statistics.md) · local review |
| statistics-006 | An infinite median is returned for a pair of identical finite values. The median of two identical finite numbers should equal either number. | [Controls](summary-statistics.md) · local review |
| structurecalc-006 | Reading neighbours from the new molecule throws NullPointerException. Both positions and the triple bond should be retained. | [Controls](structure-selection.md) · local review |
| structurecalc-007 | The returned molecule has five atoms and two bonds. The ligand has two atoms and one bond. | [Controls](structure-selection.md) · local review |
| moldisthist-010 | Reading the encoded visualization replaces the stored three-dimensional coordinates with a new planar drawing. Point centres move as well. Recover the stored conformer and derive point centres from its atom coordinates. Planar inputs should retain the existing behavior. | [Controls](visual-codec.md) · [PR 345](https://github.com/Actelion/openchemlib/pull/345) open |
| moldisthist-011 | When a sodium ion precedes C–O–N, the encoded carbon and oxygen points refer to oxygen and nitrogen after decoding. The point-to-atom mapping should identify the same atoms after unrelated isolated atoms have been removed and the molecule has been put in canonical order. | [Controls](visual-codec.md) · [PR 345](https://github.com/Actelion/openchemlib/pull/345) open |
| matrix-008 | When the second row is reshaped, the values of the first row are returned. The selected row should be copied into the requested number of columns in row-major order. | [Controls](matrix-transforms.md) · local review |
| matrix-009 | When a vector of length one is converted to a diagonal matrix, its only value is lost. The single diagonal entry should equal the input value. | [Controls](matrix-transforms.md) · local review |
| matrix-010 | With two rows, the original order is always restored by Matrix.shuffleRows(). Both orders should be possible, with all values in each row kept together. | [Controls](matrix-transforms.md) · local review |
| matrix-011 | An IndexOutOfBoundsException is thrown when a table with one label per row is formatted. Each label should be printed at the start of the corresponding row. | [Controls](matrix-transforms.md) · local review |
| matrix-012 | The separator passed to toStringWithColTags is ignored in both the header and the data. The supplied string should separate adjacent fields. | [Controls](matrix-transforms.md) · local review |
| matrix-013 | Extra tabs and line breaks are added when only part of a matrix is formatted. The same text should be produced as for a matrix containing just those rows and columns. | [Controls](matrix-transforms.md) · local review |
| wmf-001 | The text bytes are B0 FF. In a font name, Élan becomes C9 FF 61 6E. The bytes should be B0 43 for °C and C9 6C 61 6E for Élan. | [Controls](wmf-export.md) · local review |
| wmf-002 | A one-command file grows from 34 to 40 bytes after the second save. Further drawing commands are placed after the first end record. The same bytes should be written for an unchanged drawing, with one end record at the end of the file. | [Controls](wmf-export.md) · local review |
| wmf-003 | The first point of a line translated by (−12, −17) is (−9, −13). A closed polygon can also end at a different point from its start. The translated point should be (−10, −14). A closed path should return to the same rounded vertex. | [Controls](wmf-export.md) · local review |
| wmf-004 | A bridge between two carbon atoms is exported with its label and no dash contours. A dashed test line is omitted as well. The bond and the gaps between dashes should both be visible. | [Controls](wmf-export.md) · local review |
| wmf-005 | Mirroring a 2×3 image throws ArrayIndexOutOfBoundsException. A crop of an opaque top row can instead display the bottom row when a white background is supplied. Rows should be mirrored independently. Changing the background should have no effect on the selected opaque pixels. | [Controls](wmf-export.md) · local review |
| wmf-006 | The integer overload is entered repeatedly without any text being drawn. The same text outline should be produced at (12, 32) and at (12f, 32f). | [Controls](wmf-export.md) · local review |
| flexmatch-001 | After an operand is replaced, direct node and histogram lookups can return scores from the previous comparison. A smaller graph can also display rows from an earlier graph. The first lookup should describe the current query and base, regardless of which scoring method is called first. | [Controls](flex-matching.md) · local review |
| flexmatch-002 | After optimistic matching is switched on and back off, a one-bin overlap out of seven is still accepted with the default threshold of 0.15. The original threshold should be used when optimistic mode is disabled, including a threshold supplied by the caller. | [Controls](flex-matching.md) · local review |
| flexmatch-003 | The handler accepts up to 64 points. Assigning a graph with exactly 64 to the matching objective throws a limit exception. The declared maximum of 64 should be usable on both sides. A 65th point should still be rejected. | [Controls](flex-matching.md) · local review |
| flexmatch-004 | An invalid interaction type in a newly supplied query is reported as a problem with the base. An error raised by query validation should identify the query and preserve the offending type. | [Controls](flex-matching.md) · local review |
| flexmatch-005 | The score for two identical single points is 1. The recent solution contains no points and getBestMatch returns null. The existing positive score should be accompanied by the accepted mapping between the two points. | [Controls](flex-matching.md) · local review |
| flexmatch-006 | Only one of two matching atoms is colored when the first reference point is unmatched. Both matching atoms should have the same colors and radii as their corresponding reference atoms. Unmatched points should remain uncolored. | [Controls](flex-matching.md) · local review |
| flexmatch-007 | A thrown creation error is lost. The visualization is null or a failure descriptor is returned, yet getRecentException() also returns null. The original cause should remain available after a caught failure and be cleared when another creation starts. | [Controls](flex-matching.md) · local review |
| flexmatch-008 | When atom mappings are requested for phenol with an explicit O–H bond and a separate water molecule, descriptor creation throws at index 7. The two points should be returned with original atom indices, just as for the implicit hydrogen representation. | [Controls](flex-matching.md) · local review |
| flexmatch-009 | With smoothing disabled, identical two-point graphs whose only distance occupies bin zero yield NaN despite unit node and histogram scores. When every point is mapped, coverage should be complete even when the total tree length is zero. | [Controls](flex-matching.md) · local review |
| mapper-001 | An atom pair marked as forbidden in the veto matrix can still be assigned the same mapping number. The forbidden pair should remain unmatched when no other partner is available. The oxygen pair can still be mapped. | [Controls](reaction-mapping.md) · [PR 344](https://github.com/Actelion/openchemlib/pull/344) open |
| mapper-002 | When two starting sequences are tried, the score returned by the mapper can differ from the score of the mapping written to the reaction. One carbon–carbon cut suffices here. The score of the returned mapping should be −2.0. | [Controls](reaction-mapping.md) · local review |
| mapper-003 | Both carbon atoms of ethane are mapped, but zero is returned by getMappedAtomCount(). All newly assigned pairs should be counted once. | [Controls](reaction-mapping.md) · local review |
| mapper-004 | A carbon bearing an explicit carbon-13 label can be paired with an unlabeled carbon during graph expansion. The same isotope constraint as in reaction center mapping should be applied. Oxygen can still be matched. | [Controls](reaction-mapping.md) · [PR 344](https://github.com/Actelion/openchemlib/pull/344) open |
| mapper-005 | A NullPointerException is thrown when a reaction rule is built from a mapped reaction encoded without coordinates. The same penalty should be returned for the rule with or without the optional coordinates. | [Controls](reaction-mapping.md) · local review |
| mapper-007 | Equivalent ions can be left unmatched when an earlier assignment is kept despite a veto. | [Evidence](ion-paths.md) · mapper-group-002 S2-A |
| mapper-006 | With setMaximumRuleTries(1), no rule is applied even when the first matching rule improves the mapping. One actual application should be allowed. Unmatched rules should not use up the limit. | [Controls](reaction-mapping.md) · local review |
| flexmatch-010 | When the base point differs only at the highest matched query index, the two assignments compare equal even though their hash codes can differ. Every assigned pair should be compared. Insertion order and similarity score should remain irrelevant. | [Controls](graph-assignments.md) · local review |
| chirality-004 | The mirror image has the same IDCode, yet both structures are labelled this enantiomer. The mirror image is superimposable by a half-turn. The structure is meso. | [Controls](inversion-rings.md) · [PR 309](https://github.com/Actelion/openchemlib/pull/309) open |
| scaffold-001 | For cyclooctane, null is returned by both scaffold searches. The same eight-membered ring is retained in the Murcko scaffold if a separate three-membered ring is added to the input. Cyclooctane should be retained as its own scaffold and central ring system. | [Controls](scaffold-selection.md) · local review |
| scaffold-002 | With one explicit hydrogen on cyclopropane, a fourth carbon is produced during in-place skeleton conversion. An ArrayIndexOutOfBoundsException can also be thrown by the central ring search. Both operations should return the three ring atoms as in the implicit hydrogen case. | [Controls](scaffold-selection.md) · local review |
| mutator-001 | The AtomTypeList overload throws NullPointerException before any mutations can be generated. Both overloads should allow a missing table. The same unweighted choices should be generated. | [Controls](mutator.md) · local review |
| mutator-002 | For a substituted pyridine the methyl and chlorine groups remain at their original sites. The bias callback is shown the exchanged structure. The two scaffold attachments should be exchanged as proposed. Existing configurations should be retained. | [Controls](mutator.md) · local review |
| mutator-003 | In 2-methyltetrahydrofuran the methyl attachment becomes a double bond. In N-methylpyrrolidine a positively charged nitrogen can be produced. The side chain should remain singly bonded. The two double bonds belong in the ring away from the heteroatom. | [Controls](mutator.md) · [PR 308](https://github.com/Actelion/openchemlib/pull/308) open |
| mutator-004 | The mask has seven slots for toluene with an ordinary hydrogen stored as its eighth atom. The eighth slot is accessed during traversal or deletion. The methyl group should be removed and the six ring atoms should remain. | [Controls](mutator.md) · local review |
| mutator-005 | After a terminal deletion in ethanol the provider is given CO.C or CC.O. Three atoms are counted for a two-atom product. Only atoms retained in the proposed product should be counted. | [Controls](mutator.md) · local review |
| mutator-006 | A common weight of 2 gives an aromatic closure score near 4. For a five-membered closure, atom zero can be counted twice. Equal product and starting frequencies should cancel. Each ring position should contribute once. | [Controls](mutator.md) · local review |
| mutator-007 | With just the sulfonamide nitrogen weighted eightfold, both directions have a score of 10. The reported oxygen index is also the central atom index. The nitrogen should contribute to the score alongside the central atom and its carbon neighbor. The reported oxygen should be an oxo group. | [Controls](mutator.md) · local review |
| mutator-008 | Both former centers are flagged after deletion. The first validate() fails, but a second check after invalidating just the stereo helpers succeeds. The monosubstituted cyclopentane has equivalent paths around the ring. No tetrahedral configuration is needed. | [Controls](mutator-stereo.md) · local review |
| treewalk-001 | After a successful search, a larger query or a smaller molecule can produce a zero count while matches and the capacity flag still describe the previous search. A zero count should be accompanied by an empty current list and a clear capacity flag. | [Controls](tree-walk.md) · local review |
| treewalk-002 | Two ethane matches are reported in propane despite the shared middle carbon. The walker is configured for non-overlapping matches. Each atom should be used in at most one result. No maximum packing is required. | [Controls](tree-walk.md) · local review |
| treewalk-003 | An empty query throws an array index exception with both empty and nonempty targets. An empty query should return no matches, in line with SSSearcher. | [Controls](tree-walk.md) · local review |
| treewalk-004 | When a disconnected fragment passes the size checks, only one component is visited. Ring closure processing then reads an unassigned index. The single-tree limitation should be documented and reported explicitly. Returning zero could hide a real match. | [Controls](tree-walk.md) · local review |
| mmffparam-001 | The carbon coefficient is −0.010 in MMFF94s and MMFF94s+. The standard MMFF94 value is −0.011. The Merck MMFF94s parameter file supplied with Open Babel and the RDKit MMFF94s calculation agree on −0.011. | [Controls](mmff-static-plane.md) · local review |
| mfun-001 | A two-by-three matrix is reported as symmetric when its leading square is symmetric. An index error can be thrown for a tall matrix. Both orientations should return false. | [Controls](matrix-functions.md) · local review |
| mfun-002 | A factor containing NaN is returned for a symmetric matrix with determinant −3. The same exception should be raised as for a zero pivot. | [Controls](matrix-functions.md) · local review |
| mfun-003 | For two orthogonal descriptors, row −1 is returned by the single-result overload. Row 0 is returned when one result is requested from the ranked overload. An existing row should be selected even when no positive similarity is available. | [Controls](matrix-functions.md) · local review |
| mfun-004 | A column containing NaN is reported as equal to a column containing 1, even with zero tolerance. A missing value should be distinguished from a number in either order. | [Controls](matrix-functions.md) · local review |
| mfun-005 | When the first row has two values, a shorter second row is padded with zero. A third value on the second row is discarded. Rows with inconsistent counts should be rejected. | [Controls](matrix-functions.md) · local review |
| mfun-006 | The input file is left open after readCSV returns or a row length mismatch is reported. The example can be run on Linux with procfs mounted. The file opened by readCSV should be closed on both paths. | [Controls](matrix-functions.md) · local review |
| torsion-004 | An index of 888 is calculated and an ArrayIndexOutOfBoundsException is thrown. At 2.5° the wrong value is returned without an exception. A discrete score of −1.340155 is expected at 177.5° from the COD counts and the mean frequency across all 7,382 torsion IDs. | [Controls](torsion-potential-grid.md) · local review |
| frag3d-001 | Two carbon exits give the same assignment twice. Three give three identical assignments. A swapped geometry cannot be aligned. Direct access before getPermutationCount can also throw. Every same-element bijection should be available exactly once, with direct and warmed access agreeing. | [Controls](exit-geometry.md) · local review |
| frag3d-002 | After changing the selection and explicitly reinitializing, the exit count changes while the footprint, permutation count, coordinates and center can still describe the previous selection. A refreshed selection should agree with a freshly constructed geometry on the same molecule. | [Controls](exit-geometry.md) · local review |
| frag3d-003 | With an isolated selected hydrogen one unit from a carbon exit, the alignment center is 0.35 units from the carbon. The comment requires a longer virtual bond. Keeping the existing 30% increment gives a virtual root at 1.3 and a center at 0.65. | [Controls](exit-geometry.md) · local review |
| frag3d-004 | Pentane yields five fragments when the central carbon is entered first and six when an end carbon is entered first. Some branched pieces are missing in either order. Every connected set of base fragments permitted by the supplied limits should be generated once, regardless of atom order. | [Controls](exit-geometry.md) · local review |
| boron-001 | The two SMILES below are assigned one IDCode. Distinct IDCodes made with an explicit H lose their configuration when decoded. Br, Cl, F and H are distinct. Opposite configurations should have different IDCodes with either representation of H. | [Controls](main-group-stereo.md) · [PR 307](https://github.com/Actelion/openchemlib/pull/307) open |
| hidden-001 | When a MolDistHist is passed to the constructor, a NullPointerException is thrown while copying the visible points. The visible descriptor should be returned even if no molecule is attached. | [Controls](hidden-points.md) · local review |
| hidden-002 | After the returned set is cleared, two visible points are reported but both positions refer to the second point. The list of visible points and the reported size should stay consistent. | [Controls](hidden-points.md) · local review |
| hidden-003 | When a hidden point and a visible point are exchanged, the old index remains hidden. This can also happen when the nodes are sorted. The original point should still be hidden after the swap. | [Controls](hidden-points.md) · local review |
| hidden-004 | A node is returned for visible index 1 even though only one point is visible. Hiding a nonexistent point also reduces the visible count. Indices outside the corresponding range should be rejected. | [Controls](hidden-points.md) · local review |
| hidden-005 | A weight of 2 is reset to 1 when a deep copy of the visible points is requested, even with no hidden points. The assigned weights should be retained by the copied points. | [Controls](hidden-points.md) · local review |
| volumegaussian-001 | A sphere initially anchored at x = 1 with a shift of 2 is placed at x = 4 when the atom is moved to 4. Its reference stays at 1. The new reference should be 4 and the sphere should be centred at 6. | [Controls](volume-gaussians.md) · local review |
| volumegaussian-002 | The previous centre is retained when the reference and shift are replaced. Coordinate-only decoding therefore uses the template centre. The centre should always be the sum of the new reference and shift after either setter. | [Controls](volume-gaussians.md) · local review |
| volumegaussian-003 | Translating a copy moves the original sphere. The copy also loses a height previously set to 4.5. The original sphere should stay at x = 3 and the copy should retain the selected height. | [Controls](volume-gaussians.md) · local review |
| volumegaussian-004 | After translation the centre is at x = 6. Adding a zero shift sends it back to x = 3. Translations should move the reference while leaving the offset unchanged. Rotations should turn both the reference and the offset. | [Controls](volume-gaussians.md) · local review |
| ptree-001 | The carbon and oxygen volumes in methanol are 17.30360 and 9.87587 cubic angstroms. Integration up to the common plane gives 20.52440 and 9.76345 with the same radii and bond length. | [Controls](tree-descriptors.md) · local review |
| ptree-002 | Ethane compared with itself throws IndexOutOfBoundsException. Matching a two-node descriptor against itself should return one. | [Controls](tree-descriptors.md) · local review |
| ptree-003 | Successive matches of ethanol with itself report sizes 3, 5 and 7. An earlier returned match can be modified by a later search. Repeated calculations for unchanged inputs should have the same size and leave earlier results intact. | [Controls](tree-descriptors.md) · local review |
| ptree-004 | A three-node tree can split into pieces reported as size one and size three. The sizes of the two disjoint parts should sum to the size of the tree. | [Controls](tree-descriptors.md) · local review |
| ptree-005 | Even two connected nodes produce a stack overflow. The bounded test stops on the first repeated path. Each reachable node should contribute its own path from the head, respecting any blocked edges and supplied prefix. | [Controls](tree-descriptors.md) · local review |
| ptree-006 | Recalculating after changing ethanol into propane leaves the former oxygen classified as a donor and acceptor. The updated carbon should agree with a fresh calculation on propane. | [Controls](tree-descriptors.md) · local review |
| ptree-007 | A decoded failure marker causes an invalid string index when encoded. Null byte arrays are treated differently from null strings. The existing failure marker should survive both codec directions and null byte arrays should decode like null strings. | [Controls](tree-descriptors.md) · local review |
| ptree-008 | Generating a tree from an empty molecule reads the first element of a zero-length array. An empty tree can be handled by the standard calculationFailed check. | [Controls](tree-descriptors.md) · local review |
| ptree-009 | An aromatic ring node loses both explicit flags in the node and tree codecs. The two independently supplied flags should survive a round trip. | [Controls](tree-descriptors.md) · local review |
| ptree-010 | getVolumes returns the list of weights even after setVolumes is called. The stored per-atom volumes and their weights should be separately accessible. | [Controls](tree-descriptors.md) · local review |
| ptree-011 | When every candidate has score zero, the chosen match is empty and the normalized result is NaN. An available finite zero score should be retained with the sizes of the matched trees. | [Controls](tree-descriptors.md) · local review |
| dative-001 | The text is recognised as a reaction but parseReaction throws “Found more than 2 separators”. One product with a zero-order N–Cu bond should be returned for either spelling. | [Controls](dative-stereo.md) · [PR 304](https://github.com/Actelion/openchemlib/pull/304) open |
| dative-002 | A swap of Br and the platinum attachment leaves the same IDCode. Exchanging two neighbours reverses the handedness. Reversing the marker too should preserve it. | [Controls](dative-stereo.md) · [PR 304](https://github.com/Actelion/openchemlib/pull/304) open |
| dative-003 | The writer gives N.[Cu+] for N->[Cu+]. The parsed graph loses its only bond. The N–Cu bond should survive export and reimport as a zero-order edge. | [Controls](dative-stereo.md) · [PR 305](https://github.com/Actelion/openchemlib/pull/305) open |
| mmp-005 | A NullPointerException is thrown when a later property is requested and an earlier column has no long name. The requested column should still be found by its name. | [Controls](mmp-services.md) · local review |
| mmp-006 | In a transformation from an alcohol to a chloride, the structure of the chloride is written beside the name of the alcohol. The name should identify the structure and coordinates on that row. | [Controls](mmp-services.md) · [PR 306](https://github.com/Actelion/openchemlib/pull/306) open |
| mmp-007 | When a missing property is requested between A and B, three extra headings are written but no corresponding cells are added to each transformation row. The header and data rows should contain the same number of fields. | [Controls](mmp-services.md) · [PR 343](https://github.com/Actelion/openchemlib/pull/343) open |
| mmp-008 | Compound names are inserted directly into the JSON string. With a quote in the name, invalid JSON is produced. The original compound name should be recovered after JSON decoding. | [Controls](mmp-services.md) · local review |
| mmp-009 | With German number formatting, a value of 5.5 is written as 5,5. The same separator is used for averages, where invalid JSON is produced. Decimals in the JSON should be independent of the system locale. | [Controls](mmp-services.md) · local review |
| smiles-004 | Three spellings are cycled through for the example in #180, although the IDCode stays the same. Reordering atoms can change the output too. The same aromatic SMILES should be produced on every pass. | [Controls](aromatic-smiles.md) · local review |
| synthon-001 | The E/Z configuration of an alkene can be inverted when a connector is replaced. Reversing the order of the synthons can change the result. The two attachment-to-connector vectors should be antiparallel. The second attachment atom must land on the first connector, including for unequal bond lengths. | [Controls](synthon-assembly.md) · [PR 303](https://github.com/Actelion/openchemlib/pull/303) open |
| synthon-002 | When both deleted attachment bonds carry a wedge, one of the two neighboring centers can become unspecified. Both local configurations should survive substitution, regardless of the input order. | [Controls](synthon-assembly.md) · [PR 303](https://github.com/Actelion/openchemlib/pull/303) open |
| synthon-003 | A ring-closing join can give the wrong relative configuration although the product has the expected connectivity and two assigned centers. Replacing a connector by the opposite end of the same molecule should preserve the local configuration at each attachment. | [Controls](synthon-assembly.md) · [PR 303](https://github.com/Actelion/openchemlib/pull/303) open |
| pptriangle-001 | A perfect positional match is reported. The first point lands at (0, 0, 2), over 2.8 Å from its reference point. With directional matching, a valid donor match can disappear. The fit triangle should be carried into the common frame first and then into the reference frame. All three corresponding points should coincide. | [Controls](pharmacophore-triangles.md) · local review |
| pptriangle-002 | Moving a triangle 30 Å along x leaves 0.0003 Å of the translation in the overlay and lowers the geometric score to 0.999850. The score should remain 1 and the first point should land at x = 2. | [Controls](pharmacophore-triangles.md) · local review |
| pptriangle-003 | Three collinear points matched to themselves receive a perfect score, but the returned transformation stretches a 3 Å segment to about 5.196 Å. A rigid alignment must preserve distances. Three collinear points cannot define the normal required by this method. | [Controls](pharmacophore-triangles.md) · local review |
| pptriangle-004 | With MAX_TRIANGLES set to 1,000, 20 points produce 1,020 triangles. With 65 points the first batch alone produces 2,016. If MAX_TRIANGLES is a hard limit, the first 1,000 eligible triangles should be retained in the existing order. | [Controls](pharmacophore-triangles.md) · local review |
| diastereo-001 | Only one of the two middle carbons is given a stereo bond. Swapping just the hydrogen bonds changes which carbon is chosen. The two sites should be equivalent after racemisation. A stereo bond should be assigned at each middle carbon. | [Controls](diastereotopic-atoms.md) · local review |
| diastereo-002 | Four hydrogens are counted before expansion and eight afterwards. Methane contains four hydrogen atoms in either representation. | [Controls](diastereotopic-atoms.md) · local review |
| descriptor-005 | A failed binary skeleton fingerprint compared with ethanol gives NaN in one order and an exception in reverse. Both comparisons should give zero, following the base fingerprint handler. | [Controls](binary-skeleton.md) · local review |
| phesaopt-001 | With identical positions and a shared feature, a single exit vector on the fit shape gives a score of 0.8333333. Swapping the inputs gives zero. The existing mismatch rule should give zero in both directions. The issue concerns the count check even when the similarity mode is asymmetric. | [Controls](shape-optimizer.md) · local review |
| phesaopt-002 | One requested optimisation per route gives two per route. With enough candidates the default limits of 10 and 50 give 11 and 51 optimisations. Each route should optimise at most its requested positive count. If fewer candidates are available, all of them should still be processed. | [Controls](shape-optimizer.md) · local review |
| geometrycalc-001 | When the first atom supplies the shift, two atoms at x = 1 and 2 end up at 2 and 4. Adding the same shift to each atom must preserve their separation. The new positions should be 2 and 3. | [Controls](geometry-and-grid.md) · local review |
| geometrycalc-002 | A single point at 1e40 has a reported lower bound near 3.4e38. This is a numeric edge case well beyond ordinary molecular scales. For a single point, both corners of its box must equal the point. | [Controls](geometry-and-grid.md) · local review |
| molgrid-001 | An atom at 1.5 is missed with a cutoff of 2, while an atom at 0.625 is accepted with a cutoff of 0.5. The first query should return the atom at index 0. The second should return -1. | [Controls](geometry-and-grid.md) · local review |
| molgrid-002 | A move inside the existing grid throws NullPointerException when the first cell is empty. With an occupied first cell the search may stall and leave stale entries. After relocation the moved index should appear in its new cell alone, with all other indices retained. | [Controls](geometry-and-grid.md) · local review |
| hose-001 | A third, empty row is returned for the two remaining atoms. A fresh copy of the original drawing can throw ArrayIndexOutOfBoundsException. One row should be returned per atom in the prepared atom list, even on the first call. | [Controls](hose-code.md) · local review |
| hose-002 | The first shell beyond the root contains both carbon atoms after hydrogen expansion. Only the root carbon should be retained in either representation. | [Controls](hose-code.md) · local review |
| cdx-001 | Moving a drawing upward changes both exported coordinates of the second atom from 11534336 to −116508. The same normalized positions should be written after a translation. | [Controls](cdx-export.md) · local review |
| cdx-002 | Neither carbon-13 nor the negative oxygen charge is written for labelled methoxide. The isotope and charge should be included even without a stereocentre. | [Controls](cdx-export.md) · [PR 302](https://github.com/Actelion/openchemlib/pull/302) open |
| cdx-003 | Both order four and order five produce the unspecified CDX order 65535. The CDX order field should contain 8 for quadruple and 16 for quintuple bonds. | [Controls](cdx-orders.md) · [PR 341](https://github.com/Actelion/openchemlib/pull/341) open |
| cdx-004 | Bond orders 4 and 5 in CDX and CDXML are imported with order zero. The original quadruple and quintuple orders should be retained. | [Controls](cdx-orders.md) · [PR 342](https://github.com/Actelion/openchemlib/pull/342) open |
| descrouting-001 | The default handler accepts flat ethanol. A fresh handler under the same key rejects it. Both entry points should require a supplied 3D pose with explicit hydrogens. Only regular PheSA should generate poses for flat input. | [Controls](descriptor-routing.md) · local review |
| descrouting-002 | The same DescriptorInfo appears twice in the public list. Iteration produces duplicate entries even though lookup succeeds. Every short name should occur once. The first position of every descriptor should be preserved. | [Controls](descriptor-routing.md) · local review |
| descrouting-003 | The long names indicate 512 and 1024 bits. The standard handlers produce 1024 and 2048 bits, respectively. The displayed lengths should agree with both the hash widths and the stored arrays. | [Controls](descriptor-routing.md) · local review |
| phesamath-001 | A 90° turn about z produces NaN in both the matrix and its derivative. At 45° the result is finite but does not preserve lengths. The y,x entry and its derivative with respect to the z component of the axis should both equal 1 at a quarter turn. | [Controls](shape-poses.md) · local review |
| phesamath-002 | The scalar quaternion (2, 0, 0, 0) moves x from 4 to 1. A scaled quarter turn also changes the rotation direction. The scalar example should leave x at 4. Multiplying a nonzero quaternion by a moderate nonzero scalar should preserve its rotation. | [Controls](shape-poses.md) · local review |
| phesamath-003 | Moving the neighbouring carbon along its bond gives a derivative of −1.411467 even though the lone pair stays in the same direction. Reversing the comparison vector also leaves the gradient unchanged. The derivative along that bond is zero. Reversing the comparison vector reverses the signed dot product and its gradient. | [Controls](acceptor-gradient.md) · local review |
| docking-014 | With a one-start limit, a strained planar cyclohexane is scored at zero. With two starts the same refined geometry scores 24.423859. Both ChemPLP and IdoScore show the discrepancy. All minimized conformers up to and including the start limit should contribute to the reference minimum. The first reference already puts this ring above both strain thresholds. | [Controls](native-refinement.md) · local review |
| precision-001 | Positive and negative infinity compare equal in both orders. Only infinities of the same sign should compare equal. | [Controls](precision.md) · local review |
| precision-002 | A NaN in one vector compares equal to any number at that position in the other. A missing value should not match a number. | [Controls](precision.md) · local review |
| fragsearch-001 | The same ethanol product and two building blocks are returned once in each traversal order. One hit should be retained for a given product, ordered reaction participants and reaction ID. | [Controls](fragment-tree-search.md) · local review |
| fragsearch-002 | A score of about 0.908 is returned with a requested cutoff of 0.94. Only scores above the specified cutoff should be stored in the result map. | [Controls](fragment-tree-search.md) · local review |
| fragsearch-003 | A chain of 50 bonds throws an index exception. A longer chain is reduced to the two disconnected markers. Every atom of a linear connector path belongs to the minimal synthon. | [Controls](fragment-tree-search.md) · local review |
| fragsearch-004 | The reported product index of a reactant hydrogen refers to oxygen in ethanol. Each retained input atom should map to that same atom in the final product. | [Controls](fragment-tree-search.md) · [PR 340](https://github.com/Actelion/openchemlib/pull/340) open |
| fragsearch-005 | Joining two reactants closes one four-membered ring but the existing cyclopropyl group is reported as a second new ring. Only the new ring should be listed and associated with its two linker labels. | [Controls](fragment-tree-search.md) · [PR 340](https://github.com/Actelion/openchemlib/pull/340) open |
| fragsearch-006 | After ethylamine is removed from the possible products, a reused search still returns it. A new search on the same library does not. The current contents of the synthon lists should be used for each search. | [Controls](fragment-tree-search.md) · local review |
| fragsearch-007 | When both paths already occupy the entire blocks, neither pharmacophore tree is generated. The same valid closure should work for complete and trimmed paths. | [Controls](fragment-tree-search.md) · local review |
| fragsearch-008 | With directly constructed reactants, the product has a zero-order connection between carbon and oxygen. Two matching double-bond connectors should form a carbonyl regardless of prior helper calls. | [Controls](fragment-tree-search.md) · [PR 340](https://github.com/Actelion/openchemlib/pull/340) open |
| interaction-008 | In deuterated acetic acid, one oxygen is labelled COO and the other COOR. In protonated methyl acetate, an ordinary explicit hydrogen makes the second oxygen lose the ester label. The acid group should be retained on both oxygens after hydrogen isotope substitution. Making the existing proton explicit should leave both ester labels intact. | [Controls](interaction-profiles.md) · local review |
| smilemath-001 | The smallest int is rejected as a sum. Two largest ints cannot be averaged. Both results are representable in their respective return types. | [Controls](arithmetic.md) · local review |
| smilemath-002 | The self dot product of [65536, −1] is 1. The squared norm is 4294967297. | [Controls](arithmetic.md) · local review |
| smilemath-003 | The distance between opposite int endpoints is 1. The difference spans all 4294967295 units. | [Controls](arithmetic.md) · local review |
| smilemath-004 | The distance from (3,0) to (0,4) is 3. The distance should be 5. | [Controls](arithmetic.md) · local review |
| smilemath-005 | The variance of two identical integers can be negative. Two doubles two units apart can give zero. Equal samples have zero variance. A pair separated by two has sample variance two. | [Controls](arithmetic.md) · local review |
| mcsmap-001 | The convenience method returns null for CO to OC. With a searcher, an explicit product H disappears, query constraints and valence overrides can be lost, and a rejected product match leaves temporary elements on the reactant. Remapping propane after exchanging the two ends yields 1, 2, 1. The same reaction should be returned with paired map numbers on success. A failed product match should leave both molecular graphs intact. Each positive label should occur at most once per side. | [Controls](mcs-reaction-mapping.md) · local review |
| cdx-005 | Four atoms are found in a fresh molecule when the same two-atom drawing is read twice with one parser. Only the two atoms in the current input should be added. | [Controls](cdxml-import.md) · [PR 337](https://github.com/Actelion/openchemlib/pull/337) open |
| cdx-006 | Overlapping atoms are left in place when a drawing is read from bytes with coordinate cleaning enabled. The same cleanup should be applied as for string input. | [Controls](cdxml-import.md) · local review |
| cdx-007 | A double bond is dropped when Solid or Dash is specified. With Bold it is read as a single bond. All three displays are allowed for a double bond. | [Controls](cdxml-import.md) · [PR 338](https://github.com/Actelion/openchemlib/pull/338) open |
| cdx-008 | A wavy double bond is imported with type −1 and order zero. A double bond next to a wavy single can also be reduced to a single. The crossed double bond and adjacent multiple bonds should retain their orders. | [Controls](cdxml-import.md) · [PR 338](https://github.com/Actelion/openchemlib/pull/338) open |
| cdx-009 | The bond is dropped when a hollow wedge is used. An attached substituent can disappear with it. The connection and wedge direction should be preserved. | [Controls](cdxml-import.md) · [PR 338](https://github.com/Actelion/openchemlib/pull/338) open |
| cdx-010 | A nonfinite coordinate is produced when two spaces are used between x and y. The same coordinates should be read as with a single separator. | [Controls](cdxml-import.md) · local review |
| cdx-011 | Only sodium is kept when sodium fluoride is imported. The resulting charge is +1. Both ions should be retained and the total charge should be zero. | [Controls](cdxml-import.md) · [PR 339](https://github.com/Actelion/openchemlib/pull/339) open |
| cdx-012 | A CDXML fragment is rejected with a null pointer exception if a node position is omitted. Positions may be omitted and a layout should be generated. | [Controls](cdxml-import.md) · local review |
| cdx-013 | A carbon-13 label is lost when the default locale is Turkish or Azerbaijani. The same isotope should be read in every locale. | [Controls](cdxml-import.md) · [PR 300](https://github.com/Actelion/openchemlib/pull/300) open |
| cdx-014 | Methoxide oxygen is assigned a charge of +255 when its CDX charge byte is 0xff. The signed charge should be −1. | [Controls](cdxml-import.md) · [PR 301](https://github.com/Actelion/openchemlib/pull/301) open |
| divergence-001 | Comparing (0.5, 0.5) with (1, 0) returns a negative divergence. The dense to sparse overload also exchanges the arguments. Positive mass assigned zero probability by the second distribution gives positive infinity. The order of the arguments matters. | [Controls](divergence.md) · local review |
| divergence-002 | The divergence between two disjoint point masses is halved when either argument is sparse. The result is ln(2) in all representations. | [Controls](divergence.md) · local review |
| subflex-001 | After sorting, child point 0 has interaction type 390 but the reported parent has type 391. Looking up the reported parent should recover the same interaction type, coordinates and original atoms. | [Controls](subflexophores.md) · local review |
| subflex-002 | A hard acceptor loses its classification in both subset methods. Looking up a donor without a backing molecule then throws. The selected points should still be interpreted as hard pharmacophore labels. | [Controls](subflexophores.md) · local review |
| subflex-003 | After a duplicate is rejected, the active list contains one index but the count is two. A rejected inactive hit halves the ratio. Each counter should match the number of distinct indices accepted in that class. | [Controls](subflexophores.md) · local review |
| alignmentshape-010 | A copied evaluator throws when its objective and gradient are requested. Translating the copy by one unit also changes the source pose. Both the public copy constructor and clone should produce a usable evaluator with the original pose and weight. Each pose should be adjustable independently. | [Controls](rigid-overlap.md) · local review |
| smilearray-001 | Two arrays containing three values produce four entries. Five values throw an index exception. The result should contain exactly the supplied entries in order. | [Controls](array-math.md) · local review |
| smilearray-002 | The median absolute deviation of the integer endpoints and zero is reported as zero. The absolute differences from zero are 2147483648, 0 and 2147483647. The middle value is 2147483647. | [Controls](array-math.md) · local review |
| vizhelper-001 | The carbon is moved from x = 4 to zero. Its hydrogen stays at x = 3. The hydrogen should be moved to x = −1 so the C–H distance is preserved. | [Controls](visual-histogram-operations.md) · local review |
| vizhelper-002 | Two valid points on a C–O pair are rejected. Without a molecule, points may be shared and hard labels changed on the first input. Both points should be kept in the result and editing the result should leave the inputs alone. | [Controls](visual-histogram-operations.md) · local review |
| vizhelper-003 | The oxygen is given the low weight intended for carbon. A point on the last atom can also cause an array bounds exception. The first category should be assigned to oxygen, the first retained atom. | [Controls](visual-histogram-operations.md) · local review |
| rescale-001 | The two range arguments are ignored. All columns are scaled to [0, 1]. For a range from −2 to 6 the endpoints should be −2 and 6 and a constant column should use the midpoint 2. | [Controls](scaling.md) · local review |
| rescale-002 | A finite (3, 4) vector scaled by 2⁹⁰⁰ becomes (0, 0) after normalization. At 2⁻¹⁰⁰⁰ the coordinates become infinite. Changing the length should leave the unit direction (0.6, 0.8) intact. | [Controls](scaling.md) · local review |
| smileroot-001 | The cubic x³ returns NaN when bracketed by −1 and 1. The midpoint is already the root zero. | [Controls](solvers.md) · local review |
| smileroot-002 | The iteration limit is reached even after the bracket is narrower than the requested tolerance. Convergence should be recognized at the requested accuracy. | [Controls](solvers.md) · local review |
| conformerset-003 | A prefix containing three of four poses expands to four on reading. If a reflected pose is moved or the pair order is swapped, the saved coordinates can also be silently replaced. Each selected pose should be read back in its original position in the list, with its signed geometry preserved to the coordinate precision. | [Controls](shape-docking-sets.md) · [PR 299](https://github.com/Actelion/openchemlib/pull/299) open |
| molfile-004 | An isotope label is lost when MASS is written as mAsS. A wedge is also missed when CFG is written as cFg. Each spelling should be read in the same way as its uppercase form. | [Controls](reaction-isotope-files.md) · local review |
| rxn-003 | An RXN file can be left open after its contents have been read. The same happens if the header is rejected. The file should be closed on both paths. Readers supplied by the caller should remain open. | [Controls](reaction-isotope-files.md) · local review |
| rxn-004 | A V3000 reaction is rejected when the two participant counts are separated by more than one space. Extra whitespace and mixed-case literals are permitted after the fixed V30 prefix. | [Controls](reaction-isotope-files.md) · local review |
| rxn-005 | Arabic or Persian digits can appear in the V3000 reaction counts when the formatting locale is changed. The same ASCII counts should be written for a given reaction in every locale. | [Controls](reaction-isotope-files.md) · local review |
| rxn-006 | An RXN product can be returned with missing bonds even though the connection table was rejected by MolfileParser. The reaction read should fail before the incomplete molecule is added. | [Controls](reaction-isotope-files.md) · [PR 336](https://github.com/Actelion/openchemlib/pull/336) open |
| smilecorr-001 | For 2048 entries in reverse order, the Spearman correlation is 8388607. The correlation of completely reversed ranks should be −1. | [Controls](rank-statistics.md) · local review |
| smilecorr-002 | Two strictly increasing triples can return a Kendall coefficient of one third or zero. Every pair is concordant. The coefficient must be one. | [Controls](rank-statistics.md) · local review |
| smilecorr-003 | The correlation of a nonconstant vector with itself becomes zero or infinity under a change of units. A vector with positive finite variance has self-correlation one. | [Controls](rank-statistics.md) · local review |
| quickselect-001 | Selecting the third quartile of 715827883 zeros fails with index −536870911. A large right-hand partition can also have a negative pivot. Both indices should stay inside the array. Every rank of a constant array should give the same value. | [Controls](large-ranks.md) · local review |
| mmffparam-002 | In C=NN the terminal nitrogen is typed as an ordinary amine. Its two hydrogens receive type 23, and each C=N–N–H torsion has a 3.6 kcal/mol second harmonic. The NN=C and HNNC types are 10 and 28. Those entries select 6.0 kcal/mol for the torsion. The Open Babel definitions and RDKit agree on those types, although the Open Babel executable reproduces 8 and 23. | [Controls](mmff-empirical-torsions.md) · local review |
| arrayrows-001 | Different row lengths can be accepted as equal. Reversing the arguments throws an index exception. A failed copy can change earlier rows. Incompatible row lengths should be rejected in either order before any values are copied. | [Controls](matrix-shapes.md) · local review |
| depiction-002 | Atom highlights are clipped at the edges even when their colours are supplied before the view is validated. The radius of each visible atom background should be included in the fit. | [Controls](svg-semantics.md) · local review |
| depiction-003 | The SMARTS query `[O;!H1]` is drawn like an unrestricted oxygen query. Excluding neutral oxygen produces the same problem. A query marker should be shown when a constraint has no short label. | [Controls](svg-semantics.md) · local review |
| svg-001 | An extra closing group tag is written on the second call to `toString()` in nonlegacy mode. In legacy mode, event elements and their IDs are duplicated. The same SVG should be returned on repeated reads of one drawing. | [Controls](svg-semantics.md) · local review |
| svg-002 | Two drawings can be given the same generated ID. The root ID of the first can even differ from the prefix on its atom and bond event targets. The ID should stay with the drawing once assigned. | [Controls](svg-semantics.md) · local review |
| svg-003 | An atom annotation containing a supplementary Unicode character can produce malformed SVG. The character should survive XML escaping intact. | [Controls](svg-semantics.md) · local review |
| svg-004 | At a bond length of 32 pixels the requested 1.92 pixel stroke is reduced to a single pixel. The two decimal places used in rounding should be retained. | [Controls](svg-semantics.md) · local review |
| svg-005 | The entire molecule can be clipped when a rectangle away from the origin is passed to `validateView`. The drawing and its event targets should appear in the requested view. | [Controls](svg-semantics.md) · local review |
| svg-006 | A null pointer exception is thrown when a labelled molecule is painted after `setTransformation` without a separate view validation. The supplied transform should work for labelled and unlabelled atoms alike. | [Controls](svg-semantics.md) · local review |
| smiles-005 | F[CH]=[C@]=[CH]Cl causes an index error in checkAlleneInversion. The implicit-H drawing is accepted. Seven atoms should be retained and the same configuration should be read in both cases. | [Controls](reaction-smiles.md) · local review |
| smiles-006 | Equivalent six-atom spellings are read as opposite configurations. A longer product can also cause an array bounds exception. Each molecule should be read the same way as with a fresh parser. | [Controls](reaction-smiles.md) · [PR 297](https://github.com/Actelion/openchemlib/pull/297) open |
| smiles-007 | The reactant is written as [ClH:3]. Map 27 is still present on the product proton. Both occurrences of map 27 should be preserved when mapping is requested. | [Controls](reaction-smiles.md) · [PR 298](https://github.com/Actelion/openchemlib/pull/298) open |
| structurecalc-008 | The terminal carbon of a four-carbon chain stays in the xy plane after a quarter turn around the middle bond. With the axis directed along x, a positive quarter turn moves a unit y offset to z = −1 using the existing rotateC convention. Reversing the endpoints selects the other side. | [Controls](structure-rotation.md) · local review |
| complexity-001 | For CCCCNNC the counts are 3, 3, 4, 3, 2, 1. A sum of 7 is reported through the first maximum. A uniform chain has a peak size of −1. Through the three-bond peak the sum is 3 + 3 + 4 = 10. For a uniform chain the first size already reaches the maximum. | [Controls](fragment-peaks.md) · local review |
| smiles-008 | The six explicit hydrogens are retained, but an extra implicit H is assigned to every carbon. No aromatic bonds are found. Six hydrogens and six aromatic bonds should be found, as in the equivalent Kekulé structure. | [Controls](aromatic-hydrogens.md) · [PR 296](https://github.com/Actelion/openchemlib/pull/296) open |
| complexity-002 | Seven headings are printed over five values. For CCCO, the ratio 0.333 appears under Sum isomorphs and 0.693 under a coverage heading. Five headings should describe the five printed values, ending with the ratio of covered bonds and ln(unique). | [Controls](fragment-peaks.md) · local review |
| depiction-004 | After a label has been drawn in SansSerif, the same typeface is used on the next surface even when Monospaced has been selected. The label should be measured and drawn in the typeface supplied by the new graphics context. | [Controls](font-rendering.md) · local review |
| depiction-005 | When the same label is repainted after scaling, its glyphs can still be measured with the previous transform. The glyph vector and the width used for centering should be based on the active font rendering context. | [Controls](font-rendering.md) · local review |
| depiction-006 | In the deprecated AWT depictor, the mass number in `[13CH3]O` can be painted at the full carbon label size. The smaller font selected for the isotope should be used even after several switches between cached sizes. | [Controls](font-rendering.md) · local review |
| svg-007 | At a bond length of 16, a 10 px label is selected for chlorine. The SVG text is measured and written at 12 px. The same size should be used for measurement, placement and the exported text. | [Controls](font-rendering.md) · local review |
| rotation-006 | Storing the second bond of hexane in reverse changes its weight from 1.0 to 0.5 in the presence of two separate ions. A pair of conformers 10° apart is then treated as equivalent. The smaller branch contains two of eight sites, giving 2 × 2 / 8 = 0.5 in either orientation. The weighted torsion difference is 5°, below the 7.5° tolerance. | [Controls](torsion-relevance.md) · local review |
| inventor-001 | The two ring neighbours are placed on the same side of the double bond. Z is assigned when stereo is recalculated. The neighbours should be drawn on opposite sides of the double bond and E should be retained. | [Controls](large-stereo.md) · [PR 294](https://github.com/Actelion/openchemlib/pull/294) open |
| bondvector-001 | Taking the C–O bond from [C;R]CO leaves a ring condition on its carbon. The resulting fragment fails to match methanol. Reversing the query changes the result. The ring condition belongs to the omitted atom. Both orders should allow the acyclic target. | [Controls](bond-selections.md) · local review |
| inventor-002 | The 15-membered ring is assigned Z. The closure in an analogous 25-membered ring has no assigned E/Z configuration. Both rings should be assigned E. A simple polygon should make one full turn, with the last edge the same length as the others. | [Controls](ring-templates.md) · [PR 295](https://github.com/Actelion/openchemlib/pull/295) open |
| smiles-009 | Cyclopropene is found with C~1CC1 but missed with C1CC~1. Ring restrictions ending in @ can also be lost at either end. Both spellings should match cyclopropane and cyclopropene. A chain should be rejected. | [Controls](smarts-closures.md) · local review |
| mmffparam-003 | Two equivalent nitrogens in [O-][n+]1ncc[n-]1 have identical MMFF types and charges. Exchanging the localized double bond and negative charge swaps the two torsion coefficients and changes the energy at fixed coordinates. Equivalent sites should have the same coefficient. The aromatic rule gives 3.6 kcal/mol for both, matching RDKit and Open Babel. No explicit 76–82 parameter is tabulated. | [Controls](mmff-aromatic-resonance.md) · local review |
| mcs-005 | After a two-bond success, propane and hydrazine have no common bond, yet the score is 1.0. A fresh instance throws when the score is requested. A failed search should consistently report zero regardless of the previous comparison. | [Controls](fast-mcs.md) · local review |
| mcs-006 | The shared five-carbon path is missed in 24 of 120 bond orders. A three-bond path is chosen. A four-bond path exists. Five shared bonds are impossible because only the branched molecule has a degree-three atom. | [Controls](fast-mcs.md) · local review |
| mcs-007 | Propane is reported to contain a common bond with [C;R]C. Atom and bond restrictions are lost when the fragment is rebuilt. The two-atom ring query cannot match a chain. A constraint should survive copying. | [Controls](fast-mcs.md) · local review |
| shredder-001 | No fragments are returned for ethane when both size limits are set to 1. Two single-atom sets should be returned, one for each carbon index. | [Controls](shredder.md) · local review |
| shredder-002 | The two bonded pairs of ethanol are counted twice when `computeFragments()` is called after construction. The same two pairs should be returned after each call on an unchanged molecule. | [Controls](shredder.md) · local review |
| shredder-003 | For butane, eight or nine fragments are returned in one-sphere mode depending on the order in which the atoms were numbered. With terminal bonds cut, four single atoms, three pairs and two consecutive triples should be returned in every ordering. | [Controls](shredder.md) · local review |
| phesamath-004 | An axial displacement of a donor hydrogen gives a derivative of 0.15 even though the direction stays fixed. Doubling the bond length leaves the reported transverse derivative unchanged. Motion along a bond leaves its direction unchanged. At twice the length, a given transverse motion turns the bond by half as much. | [Controls](bond-direction-gradients.md) · local review |
| stereobond-004 | An allene with a wedge to H passes validation. Its configuration becomes unknown after removing H with 2D stereo repair enabled. The same configuration should be shown on a remaining single bond, as it is for a tetrahedral centre. | [Controls](hydrogen-axis-removal.md) · [PR 293](https://github.com/Actelion/openchemlib/pull/293) open |
| phesamath-005 | The nitrile nitrogen in acetonitrile gives a nonzero derivative for a displacement along the C≡N bond, even though its direction stays fixed. The axial derivative is zero. For a transverse displacement the direction changes inversely with bond length, giving 0.125 at 1.2 Å in the example. | [Controls](terminal-acceptor-gradients.md) · local review |
| smiles-010 | Trimethylamine is matched by [C,N][NH2] in guess mode. isSmarts() returns false. Methylamine should match and trimethylamine should be rejected. The comma marks a query. | [Controls](smarts-guess.md) · local review |
| structurecalc-009 | A null result is returned by `extractFragments()` even for a six-carbon chain. One component should be returned at this size, as specified in the method documentation. | [Controls](component-extraction.md) · local review |
| structurecalc-010 | A C≡N bond is reported with order zero after the two atoms are copied. Wedge bonds are also reduced to plain single bonds. The stored bond type and the direction from the first endpoint to the second should be retained. | [Controls](component-extraction.md) · [PR 292](https://github.com/Actelion/openchemlib/pull/292) open |
| phesamath-006 | Stretching a C–O bond in dimethyl ether leaves the oxygen direction unchanged, yet an axial derivative of −1/3 is returned for the first carbon. The axial derivative is zero. Turning one of the two bonds turns the bisector by half as much. This gives a transverse derivative of 1/(6√2) in the example. | [Controls](acceptor-sum-gradients.md) · local review |
| smiles-011 | Dimethyl ether is matched by `[#8][H]` in guess mode even though its oxygen has no attached hydrogen. The match should be rejected, as it is when SMARTS mode is selected explicitly. Methanol and water should still be matched. | [Controls](smarts-hydrogen.md) · local review |
| molfile-005 | Four molfile descriptors remain open after two valid reads and two rejected headers. Files opened by the parser should be closed before return. Borrowed readers should remain usable. | [Controls](molfile-streams.md) · local review |
| dbreaction-001 | After a product is added, writing its registry number throws. Inserting a reactant can also move an existing product number onto a different molecule. Registry numbers should stay with their molecules and be dropped when the participants are cleared. | [Controls](reaction-participants.md) · local review |
| rss-001 | A mapped nitrogen-containing query matches a target without nitrogen in one order. Only 12 of 24 product orders match an otherwise identical four-component reaction. Every required mapped participant must be matched, independently of component order. | [Controls](reaction-participants.md) · local review |
| rxncodec-001 | Product positions differ between the full reaction and a product-only read of the same bytes. Selecting products should preserve the same decoded coordinates. | [Controls](reaction-participants.md) · local review |
| aromaticity-001 | The same resolver returns true and then false on the two phenyl rings of biphenyl. Both calls should return true, as they do when a fresh resolver is used for each ring. | [Controls](aromatic-resolver.md) · local review |
| aromaticity-002 | In 384 of 1,152 nitromethane inputs both oxygens receive a negative charge, including the double-bonded oxygen. Only the single-bonded oxygen carries −1. The nitrogen carries +1 and the molecule is neutral. | [Controls](aromatic-resolver.md) · [PR 364](https://github.com/Actelion/openchemlib/pull/364) |
| rxsearch-004 | Two distinct reactions with allyl alcohol and propanal on opposite sides both match either strict query, even when the source provides the full reaction codes. With the codes available, only rows with the same participants on each side should match. | [Controls](reaction-search-boundaries.md) · local review |
| search-008 | Structure and reaction searches report successful completion with no hits while their only eligible row is still being checked. The interrupt flag is cleared. Wait for the worker to finish and preserve the interrupt status. | [Controls](reaction-search-boundaries.md) · local review |
| inventor-003 | A relative CO template clears the pre-existing N marker in NCO. Reusing the inventor on NCC clears the marker again without a match. Only temporary markers added during this call should be removed. Caller markers should survive. | [Controls](coordinate-templates.md) · local review |
| docking-015 | The derivative of an isolated Cl–Cl stretch is reduced from 153.502658 to 1.535027 kcal/mol/Å. When a contact is added, even the sign of a combined component can change. Above the cutoff the full derivative of the added strain energy should be included. Below it the contribution should remain zero. | [Controls](dock-cartesian.md) · local review |
| ode-001 | The ammonium row returns the previous two-atom carbonyl. On a short third row the ammonium IDCode is retained. The second row should return the one-atom ion. The third row should be empty after the label. | [Controls](ode-records.md) · [PR 363](https://github.com/Actelion/openchemlib/pull/363) |
| ode-002 | A native table written with Analyte first and Additive second returns the additive. Analyte appears among the text fields. Return the analyte and its associated coordinates and fingerprint. Only Label is a text field. | [Controls](ode-records.md) · [PR 363](https://github.com/Actelion/openchemlib/pull/363) |
| phesa-table-001 | Two array bounds exceptions arise when calculating xenon self-overlap and carbon overlap at 6 Å within a requested 7 Å cutoff. Both Gaussian products have finite integrals. Whether the public contract includes elements beyond iodine needs confirmation. | [Controls](atomic-overlap.md) · local review |
| docking-016 | With a compact synthetic receptor the default image contains five shape sites. Eight are returned after a carbon is added outside the search volume. The added atom is beyond the range of every probe. Both images should have the same eight sites. | [Controls](dock-preparation.md) · local review |
| selforganizer-007 | The same unsaturated amide gives three torsion rules in one atom order and two in the other. Changing only the order of the plane rules reproduces the difference. A torsion covered by a single plane should be skipped wherever that plane occurs. Both linker rotations should be retained. | [Controls](rule-geometry.md) · local review |
| ring-004 | The largest ring is reported as five for some labelings of a triangle fused to a four-membered ring. The shared bond shortens the five-atom perimeter. Both starting points should exclude it and leave a largest size of four. | [Controls](ring-shortcuts.md) · local review |
| extfunc-013 | Ethane is kept alongside propane even after helper preparation. A three-carbon path is also kept alongside its triangle when both are marked as fragments. Only the larger structure should remain in each proper containment pair. Duplicate entries should stay in place. | [Controls](subsumption.md) · local review |
| automap-001 | Assigning the two carbons label 42 throws ArrayIndexOutOfBoundsException before the oxygens are paired. The two carbon labels should remain 42 and both oxygens should be assigned the free label 1. | [Controls](reaction-seeds.md) · local review |
| search-009 | At a FragFp threshold of 1, CCO.NN matches ethanol with the supplied largest-fragment fingerprint and misses it with the fingerprint calculated by StructureSearch. The same query and row should match whether the requested fingerprint is supplied or calculated. | [Controls](structure-lookups.md) · local review |
| ppnode-009 | After simple mode has been selected, a request for carbon mode still gives 0.844856 for carbon versus oxygen. Comparing a realized node with 21 valid types to itself throws. The requested carbon rule excludes the cross-element pair. The wide self-comparison has a perfect match for every type. | [Controls](node-similarity.md) · local review |
| conformergen-006 | Null and unrelated objects cause exceptions in TorsionSet.equals. A one-word key compares equal to its longer prefix extension while the reverse comparison throws. Equality should be symmetric and reject null or other types. Equal keys need matching hashes. | [Controls](torsion-choices.md) · local review |
| flexogen-001 | With an always-cancelled thread master, a conformer and four heavy-atom coordinates are returned for NCCO. Without cancellation a null output list throws NullPointerException. Cancellation should stop retries. Generation should work without an output list and still update the molecule. | [Controls](flexophore-creation.md) · local review |
| shape-008 | Hexane still yields four volumes after setMaxConfs(1). A supplied thread master is never polled. The new limit should apply to the next generated ensemble. The generator should consult the supplied thread master. | [Controls](shape-handler.md) · local review |
| shape-009 | In formaldehyde the carbon and oxygen references are reversed. Reconstructed stereochemical identities differ for both tested fluoroethanol enantiomers. A deuterium update receives the ordinary hydrogen’s coordinates. Each Gaussian should still refer to its original atom. Isotope positions and molecular identity should survive the round trip. | [Controls](shape-handler.md) · [PR 361](https://github.com/Actelion/openchemlib/pull/361) |
| chemspace-001 | Adding the exchange rule through setReactions gives no products. With role A empty the nitrogen block is written under A. Four ordered pairs with only three distinct products keep the sampler running. The same two products should be generated as with constructor setup. Nitrogen belongs under B. Small symmetric libraries should finish after all pairs have been visited. | [Controls](chemical-space.md) · local review |
| syncreator-001 | The acetyl fragment is lost. Reassembly leaves CO[U] with a connector still attached. An unprepared hand-built pair of reactants can also fail during map lookup. Both pieces from the first reactant must survive in its synthon. Reassembly should recover methyl acetate without any connectors. | [Controls](chemical-space.md) · [PR 362](https://github.com/Actelion/openchemlib/pull/362) |
| disthist-004 | The 64-bin count is read as an end marker. With 80 occupied bins the decoder reads beyond its input. All 80 histogram weights should survive encoding and decoding, including edges before or after a dense one. | [Controls](flexophore-entities.md) · [PR 360](https://github.com/Actelion/openchemlib/pull/360) |
| flexentity-001 | A linker edited through its 80-bin histogram compares equal to a fresh linker but the set lookup fails. Point interaction edits give the same result. Equal objects should have equal hash codes and occupy a single entry when all changes precede insertion. | [Controls](flexophore-entities.md) · local review |
| structurecalc-011 | The surviving ligand hydrogen becomes rigid after deletion. In the second example neither the seven-carbon ligand nor the two-carbon receptor is classified. The ligand hydrogen should retain its flags. The two chains should be classified as they are after neighbour preparation. | [Controls](structure-partition.md) · local review |
| molecule3d-007 | Removing isolated atoms leaves two unbonded hydrogens from explicit water. Repeating the operation removes them too. Only isolated vertices should disappear. Explicit water should retain three atoms and both bonds on every pass. | [Controls](molecule3d-utilities.md) · local review |
| conformergen-007 | Conformer indices and torsion frequencies are emitted as character codes. Rigid fragment rows have a trailing empty field. Decimal values and data widths should agree with the headers in the three exported diagnostic tables. | [Controls](diagnostic-tables.md) · local review |
| alignmentshape-011 | Translated butane returns [0.5, 1, 0, NaN]. With only pharmacophore scoring, a 0.4 Å displacement of carbonyl dichloride has a reported slope of zero. Empty lists should give a defined score using the rigid alignment convention. The translation derivative should be about 0.516 per Å. | [Controls](shape-feature-overlap.md) · local review |
| docking-017 | Guanidinium yields two charged hydrogens at weight 1. Moving the charge changes the selected donors. Equivalent donor sites should have equal weights. Under ChemPLP’s current group rule, all six hydrogens get 1/3. | [Controls](shape-feature-overlap.md) · local review |
| descriptor-006 | With explicit hydrogens, both PathFp handlers and the 32-bit SphereFp handler read atom index 2 from a two-element array. The implicit and explicit forms should yield equal words within each handler. The metal contact and labelled hydrogen sites should remain available. | [Controls](descriptor-words.md) · local review |
| descriptor-007 | The result is NaN with a failed descriptor first. Reversing the same pair throws an array bounds exception. Return NaN for a failed count descriptor on either side, as for a null count descriptor. | [Controls](descriptor-words.md) · local review |
| descriptor-008 | After EOF, the same stream is read repeatedly and another Molecule prompt is printed on each pass. Return from the query loop when readLine reports EOF. Blank lines should still be ignored. | [Controls](descriptor-words.md) · local review |
| fragmentestimate-001 | At a two-bond limit, three of five starting bonds are visited in hexane. A complete six-bond ring gets seven starts. A short sample or a bond to an ordinary hydrogen can exceed array bounds. Each indexed bond provides one start. At small populations every available parent is retained. Expansion stays within the original bond range. | [Controls](fragment-statistics.md) · local review |
| conformergen-008 | At 31 free bonds the inferred maximum wraps to one and only one pose is returned. With limit eight the first three requests succeed. The inferred power of two should saturate before overflow. The first three requests on this fixture should succeed. | [Controls](generation-limits.md) · local review |
| graphwalker-001 | After a successful search followed by a miss, getBestScore returns NaN but getBestScoringPath still contains the old atoms. With one component ordering a previously assigned double bond becomes single. No path should be returned on a miss. Adding the unrelated component should leave the selected bond order unchanged. | [Controls](path-and-query.md) · local review |
| smiles-012 | Only the carbonyl bond is retained. A query bond before the recursive group causes an array bounds exception, and isSmarts misses recursive expressions. The nitrogen must be bonded directly to the carbonyl carbon. A bond query should be attached to that same edge. | [Controls](path-and-query.md) · local review |
| mmcif-008 | A file with .CIF.GZ or .MMCIF.GZ yields a null entry ID where the same compressed data in .cif.gz yields TEST. The entry ID should be TEST regardless of filename case or default locale. | [Controls](pdb-sections.md) · local review |
| pdb-021 | Sorting insertion codes loses nine adjacent peptide links in 3PTB on master. | [Sequence controls](peptide-order.md) · [PR 354](https://github.com/Actelion/openchemlib/pull/354) |
| pdb-020 | Mirrored alanine records give opposite CIP labels but the same identity through a template AND group. | [Controls](pdb-residue-stereo.md) · [PR 355](https://github.com/Actelion/openchemlib/pull/355) |
| pdb-019 | Both createResidue overloads return null for ILE and HIS. The geometry fallback loses the bond in a stretched Cα–Cβ control. The same template should be selected for uppercase and lowercase residue codes under every tested locale. | [Controls](pdb-sections.md) · local review |
| pls-001 | Both shuffled slices start at row zero. An exact centered fit reports mean error 5. Changing the requested factor count has no effect on the validation fit. Held-out records should be absent from training and errors should use predictions from the requested model. | [Controls](pls-validation.md) · local review |
| som-001 | The initial grid is 2 by 2. A worker reads past row 1, throws and fails to signal completion. The initial 2 by 2 and subsequent 4, 8 and 16 square grids should all be searched within their current bounds. | [Controls](som-training.md) · local review |
| som-002 | A 2 by 2 map trained on a constant stream stops moving after its first update. A radius of one also skips the positive neighbour on each axis. Both neighbours at equal distances should receive the same influence. With a radius below one, the winner should still be updated. | [Controls](som-training.md) · local review |
| som-003 | After 128 cycles over three rows, the next run requests row 2 from a two-row controller. Training a fresh set of reference vectors should begin with row 0 of the current controller. | [Controls](som-training.md) · local review |
| stringfunctions-001 | MolDistHist.read("390)") returns [(390)]. The field extracted from Aspirin</id> is irin. The bracket search should return −1 for a missing opener. The documented result for a missing tag is empty. | [Controls](string-functions.md) · local review |
| knn-001 | For increasing cosine similarities 0.6, 0.8 and 1 with responses 0, 1 and 10, the scalar two-neighbour estimate is 10. The batch result is approximately 6. The nearest two rows have scores 0.8 and 1. Their weighted mean is 6 apart from float rounding, independent of training order. | [Controls](combination-grids.md) · local review |
| similaritymc-001 | A list of three descriptors reports three comparisons but produces six results. With one CPU, the default constructor leads to an IllegalArgumentException on run, also in KNNRegression.createModel. The work count should include every queued pair, and at least one worker should be available by default. | [Controls](combination-grids.md) · local review |
| clusterer-001 | A zero maximum leaves both pair indices unset. Serial cleanup dereferences a null executor and cancellation leaves worker threads active. Count-only clustering should reach two groups. A positive threshold should keep three and workers should close on cancellation. | [Controls](descriptor-clustering.md) · local review |
| linear-002 | The mean point is shifted by half a unit and a residual of −0.5 becomes zero. The mean should match both scalar means and the residual should equal the observed value minus the fitted value. | [Controls](regression-points.md) · local review |
| fractal-001 | The adjacent columns containing four atoms and three bonds for CCNO are both headed AtomCountNonH_Structure. The numeric bond count should be headed BondCountNonH_Structure, preserving the configured suffix. | [Controls](fractal-dimension.md) · local review |
| fractal-002 | For CCNO the result states that the maximum occurs at one bond. Three missing-count markers are returned alongside the valid zero dimension. The peak is at one bond. Three unique one-bond fragments have been counted, so the maximum and the sum through that peak are both three. | [Controls](fractal-dimension.md) · local review |
| fragmentids-001 | Two three-bond IDCodes are still present after a two-bond calculation for ethanol, which has only two bonds in total. When collection is enabled, the returned lists should contain only the current molecule’s fragments, as they do with a new calculator. | [Controls](fractal-dimension.md) · local review |
| overlap-001 | When the first fragment is added to its own mask the stored hash is invalidated. Creating an XML element then fails. Extending the copy also increases coverage in the unchanged parent. The initial mask should stay usable and only the extended solution should gain the extra bonds. | [Controls](fragment-solutions.md) · local review |
| overlap-002 | An original solution and its copy compare equal but a set containing the original does not find the copy. An equal copy should have the same hash and be found without inserting a duplicate. | [Controls](fragment-solutions.md) · local review |
| mmp-010 | The property scan fails on a one-letter category and on the 95th percentile for 20 values. At 40 values the cutoffs are a rank too high. Categorical fields should be omitted and all numeric samples should be exportable. Under the existing averaging rule at exact ranks, values 1 through 20 yield 1.5 and 19.5. | [Controls](mmp-roundtrip.md) · local review |
| mmp-014 | A new key is entered in the fragment table but null is returned to the caller. A query matching two local shells scores zero on the first call and two on the second. Both identical queries should report two matching shells. The first lookup should return the registered record with its fingerprint. | [Controls](mmp-roundtrip.md) · local review |
| mmp-011 | Pentane gives 0.54931. A prepared four-carbon chain throws an array exception. A fresh manual 1-butanol graph scores zero through the fast API. The three identical C–C–C paths give zero. Butane follows the small-graph zero convention. The two distinct alcohol paths give ln(2)/2. | [Controls](property-model-boundaries.md) · local review |
| mmp-012 | Fresh methanol gives zero heavy atoms followed by a null-array failure. Adding OH after capacity growth causes an array bounds exception in three APIs. Methanol has two heavy atoms and a single donor across helper states. | [Controls](property-model-boundaries.md) · local review |
| clusterkey-001 | Membership equality ignores the choice of center, but identity hashing remains. Comparisons to null and unrelated types throw. Equal memberships must have equal hashes. Null and other types should compare unequal. | [Controls](flexophore-utilities.md) · local review |
| diversity-001 | Positions 40 and 41 are treated alike. The starting compound differs from the cosine maximum on 396 of 718 unambiguous triples. Adding a row after selection also overwrites the first candidate. Moving the same features must preserve the unique winner. An orthogonal candidate should be preferred to a duplicate of an existing compound, and supplied rows should be preserved. | [Controls](diversity-ranking.md) · local review |
| intqueue-001 | Peeking at [7,11] leaves one element and the next pop returns 11. The documented read position should be preserved, so the next pop should return 7. | [Controls](flexophore-utilities.md) · local review |
| window-001 | An isolated peak remains at 100 and a value of 50 appears in the next histogram. An end peak can throw. Only the selected histogram should be blurred, using the existing general filter convention. | [Controls](flexophore-utilities.md) · local review |
| fragmentgraph-001 | The same double bond produces different fragment bits before and after ring information is refreshed. A freshly built molecule can also cause a null or index exception. The fragment for an acyclic C=C bond should be recorded as a double bond regardless of earlier helper state. | [Controls](tree-cuts.md) · local review |
| ptree-012 | After an edge is removed, the fast pass includes both endpoints in the extension. Only the head belongs to the subtree being scored. The extension and remaining source nodes should partition the selected side of the cut. The other endpoint must be excluded. | [Controls](tree-cuts.md) · local review |
| sar-002 | Two varying positions on F–C–Cl are accepted starting at R16. The second exit vector is assigned 17 and its atom label is R1. With 17 positions and default numbering a cleared scaffold is dereferenced. The method documents a maximum group number of 16. An affected scaffold should be skipped and false returned. Other valid scaffolds should still be processed. | [Controls](scaffold-exits.md) · local review |
| subgraph-004 | The aliphatic extraction helper includes whole methylated benzene rings as long as one carbon is non-aromatic. Fewer than half of the atoms in the candidate group must be aromatic for this filter to accept it. | [Controls](scaffold-exits.md) · local review |
| subgraph-005 | Pentane returns no groups and all normal weights. Extending butane loses the new end group. Benzene and cyclohexane throw NullPointerException. Both two-carbon end groups should be mandatory. Each six-membered ring should yield a single group in general extraction. | [Controls](flexophore-wrappers.md) · local review |
| torsion-007 | A merged maximum lies outside its range or at 360°. | [Weighted checks](torsion-cycle.md) · torsion-group-006 S2-A |
| torsion-008 | Strain ignores the part of a range across zero. | [Degree grid](torsion-cycle.md) · torsion-group-006 S2-A |
| torsion-009 | A stored range can be lost when the normalized entry is absent. | [Lookup](torsion-cycle.md) · torsion-group-006 S2-A |
| force-021 | Reversing a search direction loses a lower-energy trial on a smooth quadratic. | [Impact and controls](line-recovery.md) · S2-A, local review |
| canonical-014 | Renumbering two AND groups changes the ID of the same chain or ring. | [Controls](group-order.md) · S2-A in canonical-group-012 |
| canonical-015 | Inverting the opposite single-member group on a substituted cyclobutane changes its ID. | [Controls](group-order.md) · S2-A in canonical-group-012 |
| som-004 | Restored maps lack per-row search history. | [Evidence](som-scoring.md) · som-group-001 S2-A |
| som-005 | Interpolation reads outside a singleton axis. | [Evidence](som-scoring.md) · som-group-001 S2-A |
| som-006 | A zero diagonal gives a non-finite centre weight. | [Evidence](som-scoring.md) · S1-A pooled with som-002 |
| regparams-002 | Constructor rejects its own classification defaults. | [Evidence](parameter-coverage.md) · S1-B in regparams-group-001 |
| canonical-013 | Inverting a relative group changes the IDCode while central parity is pending. | [Evidence](pending-groups.md) · S2-A pooled with canonical-012 |
| canonical-012 | Two spanning groups lose their relative configuration. | [Evidence](outside-groups.md) · S3-A held for PR 357 |
| pdb-022 | Explicit H triggers metal-bound CO recognition. | [Evidence](metal-carbonyl.md) · pdb-group-022 S2-A |
| pdb-023 | Missing C–halogen lengths penalize linear haloalkynes. | [Evidence](tree-orders.md) · pdb-group-022 S2-A |
| functional-003 | A double bond back to the same nitrogen can be counted as a second centre. | [Evidence](carbonyl-groups.md) · local S2-A |
| byteorder-001 | Prefix comparisons can be negative in both directions. | [Evidence](support-boundaries.md) · local S2-A |
| doubleformat-001 | Negative infinity loses its sign. | [Evidence](support-boundaries.md) · local S1-A |
| linefind-001 | The first read at EOF can reach a regex with a null line. | [Evidence](support-boundaries.md) · local S1-B |
| pointgrid-001 | An inclusive rectangle at the maximum coordinate can be empty. | [Evidence](support-boundaries.md) · local S1-A |
| spiro-001 | Equivalent rings can lose a junction configuration or receive the wrong molecular chirality. | [Evidence](spiro-pairs.md) · [PR 352](https://github.com/Actelion/openchemlib/pull/352) |
| numbercodec-001 | Distinct endpoints can collapse or an integer difference can be rejected. | [Packed arrays](number-encoding.md) · local S2-A |
| scale-001 | A small translation loses two ticks and an overflowing counter can exhaust the heap. | [Controls](scale-offset.md) · local S2-A |
| docking-019 | Swapping the two nitrogens in imidazolate changes the assigned charge from +1 to +2. Both outputs lose aromaticity. | [Controls](docking-nitrogen.md) · local S2-A |
| numerical-002 | The slope uses standard deviations in the wrong mode. | [Line weights](fitting.md) · S1-A |
| numerical-003 | With fixed parameters, variance can be assigned to the wrong coefficient. | [Covariance](fitting.md) · S2-A |
| chirality-007 | Reversing a redundant marker between identical arms changes identity. Reading the IDCode can also change an arm configuration. | [Controls](repeated-arms.md) · [PR 357](https://github.com/Actelion/openchemlib/pull/357) |
| torsion-006 | The 0° histogram count of 127 is returned at 355° when the mirror is generated. Reflection must leave zero fixed. | [Controls](torsion-bins.md) · torsion-group-006 S2-A |
| chirality-006 | Absolute ring configurations can be inverted during pseudo parity normalization. An encoded enantiomer must retain its handedness. | [Ring controls](uniform-rings.md) · [PR 353](https://github.com/Actelion/openchemlib/pull/353) |
| chirality-005 | The same fully specified molecule gives two IDCodes. Three absolute centers become relative after one encoding is read back. Both drawings must give one IDCode and preserve all absolute configurations. The mirror-symmetric compound has one meso form. | [Controls](nested-mirrors.md) · [PR 357](https://github.com/Actelion/openchemlib/pull/357) |
| iocl-001 | Both redirect overloads and copy(InputStream, File) close the input. In UTF-8, é across byte 512 becomes two replacement characters. Writing the same text throws BufferOverflowException. Caller-owned streams should remain open as documented. Text should survive a buffer boundary and all encoded bytes should be written. | [Controls](iocl.md) · local review |
| editorstate-001 | A newly installed nitrogen-15 ammonium ion is overwritten with ethanol and the editor reports zero reactants. The current labelled ion should remain the sole reactant, as in a new editor. | [Controls](editor-headless.md) · local review |
| editorstereo-001 | Opposite wedges become the same unspecified centre through getMolecule. With assertions enabled, setStereoBondsFromParity fails even with CIP-prepared inputs. Each enantiomer should retain its original identity after the geometry is laid out. | [Controls](editor-headless.md) · local review |
| editorundo-001 | Reaction replacement overwrites the previous graph snapshot. Text is lost, ring shortcuts cannot be undone and X creates a query list even with query editing disabled. Undo should restore the original chemistry and drawings after one user edit. Disabled query editing should prevent X from creating a halogen list. | [Controls](editor-headless.md) · local review |
| smilechol-001 | A repeated row yields a zero pivot that is accepted. The determinant of diag(1,4) from the SVD helper is reported as 16. The documented exception should be thrown for a non-positive pivot. A triangular factor of diag(1,4) has diagonal entries 1 and 2, giving determinant 4 for the original matrix. | [Controls](dense-factorizations.md) · local review |
| smilelu-001 | Pivoted inverses have permuted columns. Supplying a permutation directly can also give a determinant of the wrong sign, and a 2 × 3 LU factorization throws. Solving against identity should give the inverse. Permutation parity must agree with the sign of the determinant, and a wide factorization must stop at the last available pivot row. | [Controls](dense-factorizations.md) · local review |
| smilesvd-001 | Two singular values are returned for a 2 × 3 matrix. Three are read during the solve, condition and basis operations. For the two independent rows (3,0,4) and (0,2,0), the condition number is 2.5 and nullity is 1. The shortest solution for (5,6) is (0.6,3,0.8). | [Controls](dense-factorizations.md) · local review |
| smiledata-001 | Summarizing A=9, B=1, C=5 changes the first pair to A=1. Printing a single summary row from seven input columns throws an index exception. The same value should stay with each sample. Each summary row should have six headings from min through max. | [Controls](attribute-data.md) · local review |
| nativemdl-001 | Three linked entries return fields 11, 33, 22. Moving the first record within the file can cause the second field to disappear. Molecule loading also asserts during bond assignment. Field and catalyst order should follow the three child identifiers regardless of the start offset. The two specified configurations should be readable with assertions enabled. | [Controls](native-variation.md) · local review |
| cdx-015 | An unescaped less-than sign, ampersand or double quote makes a warning attribute malformed. A label containing the CDATA terminator alone also produces invalid XML. Non-ASCII attribute text and line breaks are changed. The converted CDXML should parse with the original warning and label intact. | [Controls](drawing-syntax.md) · local review |
| chemistryview-001 | Only the final C–N pair reaches the clipboard handler. A three-component example also keeps only the last pair. All selected components should be passed as one disconnected graph with each displayed coordinate transformation applied once. | [Controls](swing-chemistry-views.md) · [PR 359](https://github.com/Actelion/openchemlib/pull/359) |
| chemistryview-002 | Disabling an empty view and painting a detached view can throw NullPointerException. Index −1 throws instead of returning null. The view can be disabled before loading, painted offscreen and queried safely outside its molecule range. | [Controls](swing-chemistry-views.md) · [PR 359](https://github.com/Actelion/openchemlib/pull/359) |
| structureview-001 | Vertical coordinates are ignored and no notification is sent. A constructor-supplied molecule survives a clear request. A selection can dereference a removed display structure. Refresh the drawing for new coordinates, clear existing contents and ignore only genuine duplicate requests. | [Controls](swing-chemistry-views.md) · local review |
| pharmgraph-001 | C[U] throws. In O[Np] the connector merges into the oxygen group. A nine-membered cyclic ether loses one bond and changes its descriptor with atom order. The four connector roles used by the tree generator should remain identifiable. A ring above the eight-atom compression limit should remain connected around the entire cycle. | [Controls](pharmacophore-graph.md) · local review |
| rigidfragment-005 | Cancelling before the first conformer causes a NullPointerException in RigidFragmentProvider. ConformerGenerator initialization also fails with the exception. An empty result should return null from the provider and false from the generator without caching a missing conformer. | [Controls](fragment-cancellation.md) · local review |
| commandline-001 | The value of query="C=O" is returned as C. When that value is used as SMILES, a one-carbon graph is read instead of a carbonyl. Only the first equals sign should separate the key from its value. | [Controls](command-format.md) · local review |
| formatter-001 | After the European format is selected, dates use slash separators but the getter still reports SWISS. Parsing a date with no fractional seconds can yield a nonzero millisecond component. The selected mode should be returned by existing and new instances. A fixed whole-second timestamp should parse to the specified instant. | [Controls](command-format.md) · local review |
| smilegauss-001 | For [1,3] the data constructor returns √2 while the equal-weight fit returns 1. The median at zero spread lies outside the support. At extremely large or small scales a finite log density is lost. The documented maximum-likelihood fit uses the number of observations as divisor. Its scale is 1 in this example. A point mass has its median at its sole value. Changing units leaves the standardized distance unchanged. | [Controls](gaussian-mixture.md) · local review |
| smilemixture-002 | A zero draw selects a component with no weight. Use half-open cumulative intervals. | [Boundary checks](mixture-draw.md) · local review |
| smilemixture-001 | Equal unit Gaussians at −2 and 2 return variance 0.5. An observation at 50 contributes zero to the BIC score. The median of a unit Gaussian mixture centred at 10¹⁰ repeats the same bisection step. The variance is 1 + 4 = 5. The single-observation score equals its finite log density. The search should finish when no interior double remains. | [Controls](gaussian-mixture.md) · local review |
| colorhelper-001 | Brightness 0.5 leaves black unchanged. At factor 255/256, packed 0x40000000 becomes 0x41010100 and AWT throws. A neutral gray should reach the requested brightness and both brighter overloads should preserve alpha. | [Controls](color-helper.md) · local review |
| highlightmix-001 | The white midpoint is #aaaaaa. The N label and its uniform disk are both #3050f8. A zero-sized highlight can erase another. White remains white. Identical effective disk colors should result in identical label contrast decisions. A zero radius should contribute nothing. | [Controls](color-helper.md) · local review |
| pipeline-001 | When the producer closes an empty queue during get(), polling continues. A competing consumer or interrupted blocking poll can cause a null batch entry. A completed empty pipeline should return null and the batch methods should include only successful deliveries. | [Controls](pipe-delivery.md) · local review |
| boxcox-001 | At λ=0 the inverse of ln(4) returns 1. At λ=−1 the forward transform of 4 returns ln(4). exp(ln(4)) is 4. The reciprocal transform 1−1/x at x=4 is 0.75. | [Controls](regression-settings.md) · local review |
| pls-002 | At x=5 the integer and byte overloads return 10, while the double overload returns 36. The supplied exponent 0.5 is also overwritten by 0.6 during construction. For a one-factor fit of (x+1)² at λ=0.5 the transformed response is 2x. All prediction overloads should return 36 at x=5. | [Controls](regression-settings.md) · local review |
| regparams-001 | Degree 1 is read back as −1, the automatic tuning flag. Tube width 0.5 becomes 0.1. File-based PLS settings lose centering and lambda, while the properties still report the original factor count. Retain the saved configuration in the typed fields and the properties used for the next export. | [Controls](regression-settings.md) · local review |
| hashsetint-001 | The first add, remove or contains operation on a zero-capacity set throws an index exception. An empty set should accept the first value and return false for absent membership. | [Controls](sparse-support.md) · local review |
| matrixsparse-001 | The last row and column are omitted if the final complete triple is followed directly by end of file. An input with one triple can give a 0 × 0 matrix. The same complete triples should give the same shape and values with or without a trailing line separator. | [Controls](sparse-support.md) · local review |
| tablemodel-001 | The first data row has a trailing tab. On the second row, 1 and 23 are written as 123. A renamed column can still be found under its former name. Each row should have the same field boundaries as the header. Lookup by name should follow the current row and column labels. | [Controls](sparse-support.md) · local review |
| customatom-001 | Carbon accepts −1 and carries it into the next atom settings. A rejected D substitution still changes the original label and sends a change event. Both inputs should be rejected without changing the molecule, editor defaults or listener state. | [Controls](swing-input.md) · local review |
| pruningbar-001 | Dragging the lower thumb five pixels from 20–80 yields 25–85. A disabled release after a completed drag can notify again. Only the grabbed endpoint should move. A completed gesture should emit one final listener event. | [Controls](swing-input.md) · local review |
| torsion-005 | After a rejected row, the first row stays visible. A retry still returns 30° and 150° from the failed read. No partial angles should be published. The repaired table contains 35° and 155°. | [Controls](torsion-resources.md) · local review |
| smileforest-001 | With one response of 1 omitted and a fitted value of −0.5 the reported error is 2.21736. Trimming a forest to one third of its identical trees retains all of their importance. Only the omitted observation contributes, so RMSE is 1.5. Importance sums over retained trees. | [Controls](tree-forests.md) · local review |
| smiletrainer-001 | The trainer supplies a minimum leaf size of 1 or a feature count of −1. The one-third rule produces zero for narrow forests. The default entry points fit a valid model. Every prediction on a constant response of 2 should be 2. | [Controls](tree-forests.md) · local review |
| smiletree-001 | The numeric tree reports total gain 899. The same training feature gives responses 8 and −1 depending on its position. Empty rows can throw. Selecting the best split leaves squared error 1 and accounts for 160.5 of the original 161.5. Feature 2 is active in both high-response rows. | [Controls](tree-forests.md) · local review |
| surfacearea-001 | Methylborane gives 39.63 Å². One D gives 19.01 and two D give 26.86, including after standardization. The methyl and BH2 increments sum to 39.63 Å² in all three cases. Isotopic H still counts as H in this topological model. | [Controls](shape-surface.md) · local review |
| enumeration-004 | Two of four indexed products still have unknown middle parity and fail validation. Only three identities are returned. The eight assignments should cover four fully specified identities. | [Controls](dependent-centers.md) · local review |
| sketch-001 | The drawn parity survives, but the center changes from absolute to an AND group. The IDCode changes for both enantiomers. When a chiral flag is written for a molecule, its absolute stereochemistry should survive reading the same bytes. | [Controls](sketch-records.md) · [PR 358](https://github.com/Actelion/openchemlib/pull/358) |
| sketch-002 | The translated example returns oxygen as the reactant instead of carbon. One molecule is still reported on each side. A single atom at the origin acquires NaN coordinates. Translation should preserve the participants on each side. A finite point should remain finite. | [Controls](sketch-records.md) · [PR 358](https://github.com/Actelion/openchemlib/pull/358) |
| sketch-003 | The coordinate record for atom index 256 triggers ArrayIndexOutOfBoundsException. The exported chain should be read with all its atoms and bonds, including those added after the initial allocation. | [Controls](sketch-records.md) · [PR 358](https://github.com/Actelion/openchemlib/pull/358) |
| analyticalsvr-001 | For two groups of three replicates the selected width stays 0.1, tolerance becomes 1.338566 and predictions are about 1.6 and 10.4. An unbiased within-group variance of one gives the selected width 1.639402. A positive solver tolerance permits zero width on noiseless groups. | [Controls](svr-models.md) · local review |
| modelxy-001 | An indexed selection returns [2, 0] without labels. An in-place swap copies the same value twice. A matrix-only model throws on clone. Keep source indices and labels paired with each selected X/Y row. Copy from the original data and preserve absent optional metadata. | [Controls](model-rows.md) · local review |
| clipboard-001 | Plain CCO>>CC=O returns null after a stream error. RXN text written by OpenChemLib throws while decoding the whole file as a reaction code. One reactant and one product should be recovered from either text representation. | [Controls](clipboard-formats.md) · local review |
| clipboard-002 | With UTF-8 the name café is marked as four bytes instead of five. A 321-byte embedded reaction line is marked as 65 bytes. Each prefix should match its encoded payload. A block with any line above 255 bytes cannot be represented. | [Controls](clipboard-formats.md) · local review |
| smilenn-001 | The bytes for an untouched copy change after prediction on its source. Saving the last of four successive copies traverses five networks. A clone should contain its own layers and learning state. Saving it should require only one network. | [Controls](neural-regression.md) · local review |
| histogram-008 | With one observation in each of 100 bins, the 28th bin is selected at 29 percent. Generating four integer bins over ±2 billion throws. Negative column labels can be joined. The cumulative count reaches 29 in the 29th bin. Four representable intervals cover the requested span. | [Controls](rank-summaries.md) · local review |
| median-001 | In CC.O both carbons are disconnected from oxygen and both matrix entries are −1. The integer summary returns 0. The median of a slice containing 10 and 20 can be returned as 55. A constant sample should keep its value. Only the two adjacent entries in the specified slice contribute to its midpoint. | [Controls](rank-summaries.md) · local review |
| dnd-001 | V3000 returns null. Truncated methanol returns a single carbon. Reaction SMILES is reported as unsupported even though its data can be read. Return both valid molfile versions, reject parser failures and report the existing reaction SMILES flavor as supported. | [Controls](chemical-transfer.md) · local review |
| smilebbd-001 | A midpoint rounded down causes stack exhaustion. Rounding up can assign both points to the second center. Construction should finish and each point should match itself with zero error. | [Controls](gaussian-process.md) · local review |
| smilekernel-001 | At widths of 1e−200 or 1e200 the correlation between zero and one width is NaN. Both two-point fits return NaN predictions. The ratio of separation to width is exactly one. Correlation should be exp(−0.5) for both and prediction at zero should be about 0.44038. | [Controls](gaussian-process.md) · local review |
| smilekmeans-001 | Both partially observed rows are predicted as cluster zero. After one iteration the reported distortion is 146.75 for centers 2 and 11. The two rows match different centers. Squared errors of the returned assignments sum to 136. | [Controls](gaussian-process.md) · local review |
| parserutils-001 | Opening sample.cdxml#2.cdxml reads the C–O bond from sample.cdxml instead of the C–N bond in the requested drawing. The wrong drawing can even be returned after the requested file is deleted. For an absolute filesystem path, the named file should be opened. Supplying the escaped file URI already gives the intended molecule. | [Controls](parser-input.md) · local review |
| parserutils-002 | A request for 1,025 bytes transfers all 2,048 bytes. Two adjacent 152-byte CDXML records read in chunks of at most 83 bytes leave just 138 bytes for the second record. Read at most the requested byte count, whether a result array or a destination stream is used. Leave the next byte available for the next read. | [Controls](parser-input.md) · local review |
| compoundcollection-001 | A two-row append reports 2..1. Pasting methanol then ethanol puts ethanol first. Both IDCode and coordinates occupy the Structure column, and a bare IDCode throws. Report 2..3, retain paste order and keep coordinates in the declared child column when present. | [Controls](compound-collection.md) · local review |
| quicksort-001 | For bounds 750000001 to 1499999999 the compiled pivot calculation in all eleven sorting loops returns −1022483648. The midpoint 1125000000 lies within those bounds. | [Controls](paired-order.md) · local review |
| smileheap-001 | For a heap of size three, the stream 1, 2, 3, 0 leaves 0, 1, 3. The third-smallest value reported before adding zero is 2. The first rank after adding only 1 is an unused zero. Keep 0, 1, 2. The third entry of the initial triple is 3. A single value has rank zero. A seven-cluster cut must leave seven distinct groups. | [Controls](paired-order.md) · local review |
| smilebasis-001 | Four observations and two centers give Invalid maxNeighbor: 0. With two object references repeated and both already chosen, the random replacement loop never finds a candidate. Identical observations in a cluster of five give NaN at zero radius. Valid sample counts should permit fitting. Zero loss is optimal. A Gaussian basis with positive width should have unit response at its center. | [Controls](complex-and-gaussian.md) · local review |
| smilecomplex-001 | A lookup by the conjugate of 2 + 0i returns null. A value containing NaN compares unequal to itself. Equal keys must have the same hash and each object must equal itself. | [Controls](complex-and-gaussian.md) · local review |
| queryeditor-001 | X,N drops N. The range 1–2 on FCF still matches FC(F)F. Oxidation +8 throws. A disabled six-membered size blocks an acyclic match. Preserve list entries and inclusive limits, open all supported oxidation states and apply only active ring-size choices. | [Controls](query-editor.md) · local review |
| substructure-004 | An 8–11 ring query finds all twelve bonds in a 12-membered carbon ring. Exclude all twelve bonds from the 8–11 range while keeping them in the 12 or more range. | [Controls](query-editor.md) · local review |
| mmffparam-004 | A neutral ten-atom perimeter with two adjacent nitrogens is assigned two charges of −0.5. CCD 2BZ also receives a total charge of −1. Both sums should be zero. A genuine pyrazolide anion must retain its two half charges. | [Controls](mmff-five-ring.md) · local review |
| smilepair-001 | The nearest pair can be wrong after edge updates or reinsertion. | [Exhaustive checks](fast-pair.md) · local review |
| smilelinkage-001 | Merging 2 into 0 gives a squared distance of 25 to the remaining point. Reversing the IDs gives 30.625 for the same two merged points. Both centroids are at 1. Squared distance to 6 is 25 and self-distance stays zero. | [Controls](distance-matrices.md) · local review |
| smilepdist-001 | Two points separated by 3 and 4 give 5 in both triangles when squared and lower-only are both requested. A triangular array throws. Return 25 in the lower triangle and leave the upper triangle untouched. | [Controls](distance-matrices.md) · local review |
| spanningtree-001 | A triangle with edges 2, 3 and 1 in the upper half returns only the edge of weight 1. Filling the ignored lower entries with 42 changes the result to 43. The two lighter edges connect all three vertices and cost 3, regardless of the lower triangle. | [Controls](distance-matrices.md) · local review |
| queryeditor-002 | Both “exactly 0” and “at least 1” accept both methane and methanol when F is excluded. Only methane matches the zero count and only methanol matches the lower bound. Fluoromethane stays excluded. | [Controls](query-constraints.md) · local review |
| substructure-005 | A C query at −2 rejects its decoded copy. A C query at 0 accepts that same −2 fragment. Equal explicit oxidation states should match. Different explicit states should fail. | [Controls](query-constraints.md) · local review |
| goodturing-001 | 600 million singletons in 2.4 billion observations give an unseen probability near −0.31663. A terminal frequency of Integer.MAX_VALUE can give NaN class estimates. Singletons account for one quarter of this sample. Observed and unobserved probability mass must sum to one. | [Controls](sampling-and-mass.md) · local review |
| smileminimum-001 | Both minimizers throw a line-search exception when started at x = 1 for 2 + (x − 1)². A zero tolerance also loses an exact solution reached in one step. The minimum value is 2 and x should remain at 1. No descent step is required at an exact solution. | [Controls](sampling-and-mass.md) · local review |
| smileweights-001 | With seed 23 and weights [0, 0.125], index zero is returned in 13 of 32 draws. Multiplying both weights of [0.25, 0.75] by four changes the sampled indices. Only the positive entry may be selected. A common scale factor must preserve the distribution. | [Controls](sampling-and-mass.md) · local review |
| modelerror-001 | Four errors of 4,294,967,296 yield a minimum of 2,147,483,647. Equal absolute errors have the same minimum, mean, median and maximum. | [Controls](prediction-scales.md) · local review |
| smilelanczos-001 | The scalar matrix [4] triggers a starting-vector exception with seed 1. With seed 2 the eigenvalue is 4. A nonzero normalized starting vector in one dimension is already an eigenvector. The eigenvalue must be 4 for both seeds. | [Controls](prediction-scales.md) · local review |
| wmf-007 | A black CO at (11, 21) is red at (21, 41) while the child is live or at (41, 61) once disposed. The original CO remains black at (11, 21) in either order. Only the child oxygen is red at (41, 61). | [Controls](wmf-copies.md) · local review |
| errorreport-001 | The full report contains the message. The short report throws ArrayIndexOutOfBoundsException. The message should remain available even when the first frame is absent. | [Controls](unique-views.md) · local review |
| uniquelist-001 | Only the sorted array includes a value added with addIfNew. A duplicate positional insert increases the original array length. Removals and resets can leave stale values. Both views should contain each key once. Clearing either list should remove all of its entries. | [Controls](unique-views.md) · local review |
| slidingwindow-001 | Filtering [0,0,0] with [0.25,0.5,0.25] produces [1.5,1.5,1.5]. The weighted sum of zero inputs stays zero, including at padded boundaries. | [Controls](numerical-storage.md) · local review |
| verticalflow-001 | For four 15-unit controls in a 31 × 92 panel, the final control is placed at (0, 0). At (8, 67), the last control leaves the four-unit gap and six-unit bottom inset. | [Controls](layout-measurement.md) · local review |
| bondvector-002 | Both selections from explicit-hydrogen ethanol are consumed. Two exceptions are printed and no fragment is returned. Two fragments, one C–C and one C–O. O–H is not selected. | [Controls](masked-edit-paths.md) · local review |
| frag3d-005 | Decoding the horizontal fragment gives two atoms and a carbon–carbon distance of 1.50 Å. Like the rotated control, the fragment should have four atoms and a carbon–carbon distance of 1.20 Å to two decimal places. | [Controls](planar-fragments.md) · local review |
| structureselection-001 | A match is reported only when the wrong oxygen is bonded. Only the bond to the movable oxygen should be matched. | [Controls](movable-match.md) · local review |
| molfile-006 | V3000 overwrites the list atom with zero. V2000 can drop previously read properties on singleton inclusion lists. A longer V3000 list can also be counted as a Markush attachment point. Oxygen-18 should remain oxygen-18 with the same charge and map. A nitrogen or oxygen list should remain distinct from an attachment point. | [Controls](review-markush.md) · local review |
| smilecov-001 | Translating two columns by 2^52 changes their covariance from about −1/6 to +1/2. The correlation changes sign. Adding an exactly represented constant without rounding any input differences preserves sample covariance and correlation. | [Controls](matrix-location.md) · local review |
| hidden-006 | A copied five-point view reports five visible points but throws on index four when the original destination held two points. All visible positions must point at the corresponding copied nodes, even when the destination changes size. | [Controls](visibility-destination.md) · local review |
| smiles-013 | Automatic parsing of [$([NH]1CC1)] allows N-methylaziridine as well as aziridine. The query requires an N–H bond. The methylated nitrogen must not match. | [Controls](smarts-recursive-modes.md) · local review |
| docking-018 | On fresh H–O–H the oxygen is assigned a hydrogen coordinate and an empty ChemPLP site scores 120.8355. The oxygen must stay at the origin. The strain lies below the cutoff and the site must score zero. | [Controls](ligand-order.md) · local review |
| ring-006 | A bond in a triangle has minimum ring size three and a false small-ring flag when the collection reaches its limit. | [Controls](cycle-span.md#separate-small-ring-flag-check--ring-006) · local review |
| ring-005 | A 16-sided carbon prism takes 13,823,795 neighbour reads to collect 1,025 rings. Paths that can never close should be skipped. The same collection takes 70,655 reads. | [Controls](ring-walk.md) · local review |
| reaction-016 | After two rejected remaps the reactant count grows from two to four. On error 9 no duplicate should be inserted. Successful remapping still adds exactly one reactant. | [Controls](reaction-classification.md) · local review |
| canonical-008 | Renaming two OR groups produces two IDCodes for the same drawing. The second changes on a decode and encode cycle. Group labels carry no chemical information. Both assignments must give one stable IDCode. | [Controls](or-group-ranking.md) · [PR 357](https://github.com/Actelion/openchemlib/pull/357) |
| canonical-009 | Swapping two AND group numbers changes eight of sixteen IDCodes on a symmetric four-centre chain. Equivalent group names must preserve the ID. Three relative classes should remain. | [Controls](equal-group-ranks.md) · [PR 357](https://github.com/Actelion/openchemlib/pull/357) |
| canonical-010 | Reversing both members of a middle AND pair produces a different IDCode. Reversing the entire group preserves its relative configuration and must preserve the key. | [Controls](relative-parity-order.md) · [PR 357](https://github.com/Actelion/openchemlib/pull/357) |
| hidden-007 | An oxygen acceptor in hard mode loses its acceptor flag after the nitrogen is hidden and the visible descriptor is copied. The retained point must still represent the oxygen acceptor under the original mode. | [Controls](visible-mode.md) · local review |
| vizhelper-004 | After an oxygen and nitrogen swap, the mandatory flag follows the old slot and marks nitrogen. The mandatory label belongs to oxygen, regardless of the current slot. | [Controls](visible-mode.md) · local review |
| editorstate-002 | Clearing before first paint leaves two reaction participants with zero combined atoms. Undo then reports one reactant and no product. A clear must remove all participants, and undo must restore one reactant and one product. | [Controls](review-editor.md) · local review |

## Documentation only

| ID | Observation | Follow-up |
|---|---|---|
| shredder-004 | FragmentGenerator masks refer to indices after helper preparation in the input molecule. Javadoc only, unchanged bytecode with debug information disabled. | [Controls](shredder.md) · local review |
| reactor-005 | The two-argument constructor does not enable full mapping. The isolated Javadoc correction leaves bytecode unchanged. | [Controls](reactor.md) · local review |
| geometry-002 | The estimate for an unbonded molecule is 60% of the shortest positive distance. | [Controls](molecule-geometry.md) · local review |
| ring-003 | Six per-member flag queries return false when aromaticity is skipped. Only the ring-level methods throw. | [Controls](ring-features.md) · local review |
| radii-001 | The covalent table matches the maximum of the available bond orders. Its single-bond description is inaccurate for 14 elements. | [Controls](radius-keys.md) · [PR 278](https://github.com/Actelion/openchemlib/pull/278) merged |
| flexophore-003 | The highest bin starts at 79/80 of the range. Its relative position is documented as 1. | [Controls](flexophore-clusters.md) · [PR 276](https://github.com/Actelion/openchemlib/pull/276) open |
| substructure-002 | Exclusion-only queries have deliberate support despite an older Javadoc statement. | [Controls](substructure-audit.md) · [PR 223](https://github.com/Actelion/openchemlib/pull/223) merged |

## Additional upstream check

On [upstream master at 9cb9923f](https://github.com/Actelion/openchemlib/commit/9cb9923fa12d12cf5bf4cbf466fcb8e04b927f23)
the unmodified build SHA-256 was
f7ee077f46f31777583820544e8f0d2fa6c534a94f3c71b0eb14b87528d59017.
Using this JAR in place of the pin in a separate headless JVM, all 20
SearchReactionTest, DepictionTest and ShapeTest methods passed with no skips.
This reproduces the five new findings. The independent Refute.java probe
also reproduced 16 stale mode switches and 16 rejected bijections.

Scratch copies of the five characterization tests were changed to require
the expected behaviour. Exactly those five failed against master. All 20
then passed with five experimental classes compiled into a temporary
classpath overlay. The changes invalidated both search feature sets when
the mode changed, allowed equality to the highest map number, reset the
depictor color cache after setting RGB, skipped empty-point normalization
and returned the static simple-point decoder result. These combined
experiments establish plausible causes. The five changes were subsequently built and
tested separately and submitted as PRs 190–194. The reaction fix also
rejects zero explicitly. Each PR changes one Java file.

An initial byte equality check on the complete re-encoded volume failed.
AtomicGaussian encodes coordinates at precision 13. The revised scratch
probe retained exact donor encoding, type and center through two cycles
and required atomic coordinate drift below 4/8192 Å over two encodings.
This is exploratory evidence. The pinned tests and tolerances are unchanged.

## Review required

The maintainer or independent scientific reviewer should assess each
contract, impact and scope against the pin, examine the paired controls,
and record a decision with the [review input hashes](../validation/review-inputs.json).
Keep the expected chemistry and the exact historical observation separately.
A merge requires replay on both revisions. It cannot promote an observation
or change the reference lock on its own.

## Additional challenges

The first experimental change to the reaction upper bound exposed a second
condition. If zero is allowed, both unmapped methane and a partial map
with one shared zero are incorrectly accepted. SearchReactionTest now
rejects both. A revised scratch guard also rejected zero. The combined
overlay again passed 20 tests. Direct mapping probes rejected [0], [0,1]
and [1,1] while accepting [1], [1,2] and [7,11]. Exclusion groups and
hydrogen-specific semantics still require review.

Independent headless rendering with librsvg 2.58.0 at 320 by 200 pixels
confirmed that removing the highlighted C changed zero pixels. Recoloring
only that C black changed 113. Removing O changed 148. This confirms the
C was invisible in that rendering.

A separate PheSA replay used two identical four-carbon volumes translated
to their centers of mass. Both had empty point lists. All four fixed-pose
outputs were zero at weights 0 and 0.5. A simple acceptor at (1,2,3) also
lost its center via fromString even with a non-null molecule.

## Replay after merges through PR 204

The [upstream revision after 17 merges](https://github.com/Actelion/openchemlib/commit/ba479e53e5814c38c7c94320ea79e4d56567d33d)
passed 185 portable JUnit methods with corrected assertions for the merged
changes only. The additional local fixes for 17 findings in six domains
were then tested together with corresponding corrected expectations.
All 185 passed again. The test checking the pinned JAR path was excluded.
Both runs reproduced the 36 pilot responses and 52 state traces. This
comparison used local OpenJDK 21 Maven builds. Library changes also
compiled against the Java 8 API. These overlays remain separate from
the reference suite. After the missing OXT case was expanded to all 20 standard amino acids,
a joint patch for pdb-001, pdb-003 and pdb-005 replaced the earlier
two candidates. The same checks passed again on both builds. The joint
build SHA-256 was 27eb549f88425c89c4441b82c2367e00f5837f5d8f5f72beb8639c88e902fa96.

The first two approvals from the local review queue created PRs 208 and
209, 84 seconds apart. The submitted titles, bodies, head commits,
changed paths and blob IDs were checked against the approved copies.

## Replay after PR 207

[24c640de](https://github.com/Actelion/openchemlib/commit/24c640def0bdbf40143d8942a677c18f721695d8)
included 19 merged patches. PR 205 was still open. All 231 portable tests
passed on that revision and on a separate combined build with corrections for
48 of 49 findings. The PR 205 characterization remained unchanged. Each build used expectations for the changes it contained.
Both reproduced all 52 traces and 36 pilot results. Only the JAR location
check is specific to the pin. The two local JAR SHA-256 values were
`5c9118afd0041abafac9c920da11f8e7338b2706050f79c66f3fa2ab8b909942`
and `be07842b63efa87ae3730e77c148b1c8c7fa11cdcbf0a9a30a3fd44cb06ece7b`.
The combined build includes the documentation-only change where applicable.
The standardization patches were also tested individually on 2d39ecf3 and
24c640de. The four alignment patches were checked individually on 24c640de,
which includes the thread-copy correction. All seven compiled against
the Java 8 API.

The [local review app](http://127.0.0.1:8765/) records explicit approvals
and checks the saved draft before sending. The user service polls every
ten seconds and waits at least 65 seconds after a submission before
starting another. The merge timer tracks newly created numbers. CI on
[211](https://github.com/Actelion/openchemlib/pull/211) and
[218](https://github.com/Actelion/openchemlib/actions/runs/50673224420)
reported HTTP 429 for JavaFX from Maven Central before Java 25 compilation.

## Full comparison through the atom type audit

At [ec326832](https://github.com/Actelion/openchemlib/commit/ec3268328c93dc07c2ffbc76df6033afe5ca2cf4)
22 patches were merged. All 245 portable methods passed with expectations
for those merges. A separate local build combined patches addressing all
52 findings, including PR 205. All 245 tests passed again with corrected
expectations. Both replays reproduced 52 traces and 36 pilot payloads.
Local build hashes were
`95f38a85cdc2bf4eda6a676f602f3cc57da654d52785f9cec9ffb661c9bb1665`
and `ce0aa93f95f475f6c966a010292760aaf5ebd50d12669cbcafab77cd868ffb22`.
The three additional patches were tested individually against 24c640de
and compiled with the Java 8 API. All other draft records remain local
until approved. Merge status does not change the locked reference.

## Replay through PR 212

The 267 portable tests passed on ec326832, on [56afe699](https://github.com/Actelion/openchemlib/commit/56afe699208910d002a6fad4ef1944faac17ad61)
with 24 merged changes, and on a combined local build covering all 55
findings. Each run used the corresponding corrected assertions. All three
matched the pilot and state replays. The latter two build SHA-256 values
were `b5b9c281c4732d0c9cf8416adec6546216395107c39b17be5cd863c730381013`
and `0a4627b6729562173405684665c7139e7b6f2b721eadbf8d2e7b2c052730fa2c`.
The [upstream workflow](https://github.com/Actelion/openchemlib/actions/runs/50675830686)
passed five Java builds. Its deployment step failed while extracting
the version. The log did not identify the cause.

PRs 208–247 matched the reviewed titles, bodies and commits. The shortest
interval was 74 seconds. The watcher now checks recent statuses in one
authenticated request after a series of individual anonymous requests
hit the API limit. Merge status is recorded separately from pin disposition.

## PR 214 and hosted replay

[45b1a43f](https://github.com/Actelion/openchemlib/commit/45b1a43f55c830e6ee7d9f9d1d558a2d7cdefe8a)
included 26 merged PRs. The local JAR digest was
`314e65ba870363519cf8675854a44e6cc19f207aa9aea33f2023fd5d84537547`.
All 267 portable methods, 52 traces and 36 pilot cases passed with
matching expectations. PR 205 remained open. On the pin the
[hosted run](https://github.com/ManuelSe/ocl-rs/actions/runs/50676673715)
passed both jobs. The downloaded artifact matched its committed input
index and all output digests. Eight reports also matched local bytes,
including the per-signature table, scope, reach, unentered signatures,
selected class metrics, both mutation reports and JUnit method list.

## Submitted patches through PR 234

Starting from 24c640de, merging PR 205 and the approved commits for
208–233 produced the same tree as the local integration build.
After adding PR 234, the JAR SHA-256 was
`e8d62f90084f4b7dddd9616388738bd9a9b244fbc835e62ec0f293da27cc20be`.
Both builds passed all 267 portable tests with matching expectations,
52 traces and 36 pilot cases. The second build checked independent
pose copies while retaining the original line search characterization.

The [Java 21 job for PR 233](https://github.com/Actelion/openchemlib/actions/runs/50677665439)
stopped before compilation when Maven Central returned HTTP 429 for
JavaFX dependencies.

## Submitted patches through PR 239

All 52 cards at this checkpoint were submitted. The 32 approvals for PRs 208–239
matched the remote head commits, titles, bodies and changed files. The
combined tree from PR 235 plus the four remaining approved changes
built locally with JAR SHA-256
`eb7bdba90fa5f514a80cba9d032c3c2a9b1ee6363c34e2648047a8690209c93a`.
All 267 portable tests passed with corrected expectations. The original
52 state traces and 36 pilot responses still matched. The upstream jobs
for [PR 238](https://github.com/Actelion/openchemlib/actions/runs/50678612463)
and [PR 239](https://github.com/Actelion/openchemlib/actions/runs/50678944812)
encountered HTTP 429 while resolving JavaFX from Maven Central.

## Transformation and bit-vector replays

The [transformation](transform-panel.md) and [bit-vector](bitvector-panel.md)
panels add five independent fixes. The local build containing the submitted
changes through PR 239 plus these five patches has JAR SHA-256
`136b809873adcb40c7fb23d7703125482a11ea033cac9e7f2f6bd78c64865c93`.
All 303 portable methods passed with the corresponding assertions.
The 52 traces and 36 pilot payloads matched their provisional records.

[ScaleAuditTest](../validation/java/src/test/java/ScaleAuditTest.java)
replays Java Random seed 318004. Each of 4,096 trials draws four integer
components from −50 through 50, then two counts from 1 through 1,000,000.
No sampled quaternion was zero. Compute the Hamilton product q p q*
for p = (0,3,4,−2) before dividing by the squared norm. At this scale
intermediate products are exact. The 1e−13 component threshold allows
rounding during normalization and matrix multiplication on coordinates
of magnitude below 6. Compare one-dimensional Tanimoto using exact
long products with one binary64 division. No product exceeds 10¹².

All 4,096 rotations and 4,089 similarities disagreed on the pin and on
the joint build through PR 239. These are counts for these generated
inputs only. The five changes together yielded zero disagreements,
with maximum rotation error 2.67e−15 or less. Counts are secondary to
the minimal regression witnesses. They do not identify every failing
input and cannot establish equivalence on their own.

## Concurrent decoding

The [first-use watchpoint](publication-audit.md) reproduced a null second
lookup table on three original builds. The submitted changes through
PR 245 compiled together. Local JAR SHA-256 was
`d5d7e4acc7b1f7238a943ae966e90d7adef6d848642ee17db2385977cdc386ab`.
With corrected expectations all 315 portable tests passed. All 52 state
sequences and 36 pilot cases still matched. The first 38 approvals from
the app matched their reviewed commits, titles and descriptions.

PRs 240–244 passed their hosted builds. The [Java 17 job on PR 245](https://github.com/Actelion/openchemlib/actions/runs/50681430297)
received HTTP 429 from Maven Central for JavaFX before compilation.

## Optimizer scale check

The build containing PRs 188–245 and the force-003 patch had JAR SHA-256
`73bce4f94b7e94d2c1b95534524c9426a7d91682a63ab5283bae64c0f5b9fc28`.
With corresponding assertions, 323 portable tests passed. The 36 pilot
responses and 52 state traces matched. The [stopping comparison](scale-gradient-audit.md)
can change even when an individual step is identical.

The [hosted build for PR 246](https://github.com/Actelion/openchemlib/actions/runs/50682180055) passed.

After the five additional [mutation checks](mutations.md), the same
combined JAR passed 324 portable tests with corrected expectations.
The pin-specific origin test is intentionally excluded from this
comparison. All 36 pilot cases and 52 state traces still matched.

## Canonical ranking

[PR 247](https://github.com/Actelion/openchemlib/pull/247) changes one
shift in the ranking mask. The [molecular example](canonical-audit.md)
was added to the description after submission. The patch stayed at
`31038983667670269b01deadd282ed759dd9c2d8`. All five
[Java builds](https://github.com/Actelion/openchemlib/actions/runs/50684286819)
passed. The live and offline review views were checked on all 60 cards.

## Upstream replay on 2026-12-21

Twelve more PRs were merged after 45b1a43f. At
[8172df5a](https://github.com/Actelion/openchemlib/commit/8172df5a5735afac3e97c3195ffe722b7f9ec5f7) the tracker listed 38 merged and 22 open.
The new merges were 217, 219, 221, 223, 228, 236, 238, 239, 240, 241,
244 and 247. Build the clean upstream revision separately from the pin
with the Maven wrapper under JDK 21. Local JAR SHA-256 was
`5f58f6a3e743a46612dbb46653f8c594443f8ff03c33a17392da98845bdd5ce9`.

Use the corrected assertions from the corresponding review cards only
for merged fixes. Retain the other characterizations. PR 223 changes
documentation. In ScaleAuditTest the Tanimoto mismatch count changed
from 4,089 to zero after PR 241. All 4,096 non-unit quaternion examples
still differed on this revision. The mixed result is expected while
PR 242 is open. With this distinction the portable replay passed 329
tests without skips. The JAR origin assertion applies only to the pin.
The 52 state sequences and 36 pilot cases matched. The accepted pin
and disposition requirements remain unchanged.

## Assignment, ionization and reaction coordinates

Five isolated patches were built on 8172df5a. For each corrected pair,
the regression failed and its control passed on the pin and the parent.
Both passed on the corresponding patch. The five changes together
produced a local JAR with SHA-256
`ca58309e3f48b85ae2680444bbf64b83e5276e55a8ffb14707060085dc28fc81`.
The expanded replay on the parent and on this build passed 349 portable
methods each with the appropriate expectations. Both reproduced 52 state
sequences and 36 pilot payloads. Checks include
[assignment](assignment-panel.md), [ionization](ionization-panel.md),
[catalyst stereo](catalyst-stereo.md) and [reaction fields](reaction-3d.md).

## Docking, torsions and stereochemistry

The [dock ranking](dock-ranking.md), [near-planar torsion](torsion-parameters.md),
[pseudoasymmetry](pseudo-stereo.md) and [mirror matching](mirror-balance.md)
panels use 8172df5a as their separate upstream parent. Each isolated
comparison passed its corrected witness and paired control. A local
combination including the earlier fixes passed all 372 portable methods
under the [correction check](correction-checks.md). Local JAR SHA-256
`7a4510e36fc0b25a4d8aeb5b90b7bf86eb0529fec5105541d3f2c453ec78b2b8`.
This experimental build combines classes from multiple patch branches.
It has no release or reference status.

The additional balanced-arm round trip exposed chirality-003. The same
one-to-one matching patch addresses both findings in PR 258. The expanded
comparison passed 373 portable methods. The [whole-molecule check](torsion-sweep.md)
covers force-004 separately.

PRs 248–258 were submitted after individual approvals. GitHub timestamps
across PRs 208–258 were at least 74 seconds apart. Three CI runs encountered
HTTP 429 while downloading the JavaFX controls POM from Maven Central,
before compilation on the affected JDK. See the jobs for
[251](https://github.com/Actelion/openchemlib/actions/runs/50898141367),
[252](https://github.com/Actelion/openchemlib/actions/runs/50898381130)
and [258](https://github.com/Actelion/openchemlib/actions/runs/50899917578).

### Draft examples checked on 2026-12-21

The Java snippets in the four drafts below were compiled on JDK 21 and
run against 8172df5a and each isolated correction. The rendered code and
Markdown were compared with the executed excerpts in both review previews.

| Draft | Parent | Isolated change |
|---|---|---|
| mmp-002 | Nonane linker size 2 | 1 |
| sd-001 | NullPointerException opening gzip SD | First record read |
| sd-002 | NullPointerException for an unknown descriptor | null |
| sd-003 | isOpen() true after close | false |

After approval the snippets in PRs 266–269 were compared with the tested
text on GitHub and matched exactly. Further Maven Central HTTP 429 errors
were seen while downloading JavaFX before compilation on
[260](https://github.com/Actelion/openchemlib/actions/runs/50902183080),
[265](https://github.com/Actelion/openchemlib/actions/runs/50903737235)
[267](https://github.com/Actelion/openchemlib/actions/runs/50904640394),
and [270](https://github.com/Actelion/openchemlib/actions/runs/50905344694).

The standalone examples for force-005 and force-006 were compiled with
`javac --release 8` and run against 8172df5a and the individual patches.
The angle changed from NaN to π. Equality of three vector pairs changed
from true, true, false to false, false, false. The latter change affects
external callers relying on tolerance. See [vector checks](vector-geometry.md).

PRs 259–271 were submitted after approval. Their GitHub titles, bodies,
commit IDs, file lists and blobs were checked against the reviewed changes.
The minimum interval across PRs 208–271 was 74 seconds.

### Conformer readers

Two independent changes were checked on 8172df5a. In idcoords-001,
[coordinate decoding](coordinate-decoding.md) affects individual poses.
In conformerset-001, the [byte-array constructor](conformer-set.md)
reads past the last separator independently of how poses are decoded.
Separate Maven builds passed. Both Java examples were compiled against
the parent and executed on the parent and isolated fixes. The text was
checked in live and offline previews. Together the patches passed the
960-set experiment.

## Release replay on 2026-12-26

All 86 submitted PRs through #273 were merged when checked. The upstream
comparison against 4a80692d978b4b6fa38967e702209d8f57c986aa found 183
commits, 70 directly changed sources, 462 transitive dependents and
3,143 affected symbols relative to the pin. The remaining changed file
was the Maven POM. No resources changed.

Build the 2026.12.2 tag (fca222ead6ce1ecb0e0c419c4e0e546bb68f46c9)
and the snapshot above in separate checkouts using the Maven wrapper
and JDK 21. Only the POM version differs. At fd0ef4f the 433 portable
comparisons passed on both, including a second release run. With the
seven boundary tests added, all 440 passed on the release. Only the
pin-specific origin assertion is excluded. Use the test revision of
interest when running `python3 scripts/challenge.py candidate.jar`.

The [release CCD replay](../reports/ccd-release26.json) passed two runs
on 41,857 development records, including WUX. Against the earlier
isolated WUX fix, changes in 104 records were confined to the x and y
coordinates of generated layouts. The 10,569 reserved records were
not used. See [CCD protocol](ccd.md).

## December 26 local proposals

Thirteen proposals were staged for local review on 4a80692d. The exact
fenced Java examples in the review app were compiled against the Java 8
API. All 13 reproduced on the reference pin, release and snapshot.
Each printed its expected result with the isolated change and again with
all changes together. Each isolated build also ran its corrected JUnit
witness and its paired control. The [candidate replay](correction-checks.md)
on the release required 17 failing methods for these 13 findings. Four
additional failures are consequences of io-006. All 512 portable methods
passed on the combined candidate. Neither run updates the pin.

The local combined JAR had SHA-256
`74724619df4e9d407dcb9ecbe8a8830a7891c1df870670527512e709f9b8e095`.
Both [CCD passes](../reports/ccd-combined29.json) matched the development
expectations on 41,857 inputs. Compared with the corresponding release
passes, changes affected 109 and 103 records respectively, exclusively
x and y coordinates of generated layouts. No reserved case was evaluated.

The subsequent [empty histogram copy](flexophore-index.md) raised the
local set to fourteen behavioral proposals. All fourteen examples were
rerun on the pin, release, snapshot, individual changes and combined
build. The combined JAR with SHA-256
`9bb81d856d24ad5a459c150c50c6d19517d629b286283a7d87fd54bdb21ffa98`
passed all 518 portable checks. Both the release and snapshot reproduced
the expected 18 failures and 500 passes.

The [cluster comparison](flexophore-clusters.md) adds one behavioral
proposal and one comment correction. All fifteen behavioral examples
reproduced on each of the three unchanged builds. Each passed with
its isolated change and again with all fifteen changes. The combined
JAR with SHA-256
`66b28da19dbbf3f888e86c9e90d25d5c6cfef9aecc3af019bd037d0633a983f0`
passed 522 portable checks. The two documentation proposals leave the
respective class files unchanged.

A [downstream check](flexophore-clusters.md#flexophore-004-and-the-combined-proposal)
found that the loop change alone exposed an existing write beyond
the interaction array on additional inputs. The unapproved loop draft
was replaced with a joint proposal for flexophore-002 and flexophore-004.
These sixteen behavioral findings are covered by fifteen drafts. Two
further proposals concern documentation only. The combined JAR with
SHA-256 `738b66bd332f091f367c630884049693d8d1c51c44045c5e7b8c73fb2ab33bc9`
passed 524 portable checks. All sixteen examples were reproduced on the
pin, 2026.12.2 and 4a80692d and corrected on their respective branches
and the combined build.

## December 27 submission check

All 17 approved proposals were submitted as PRs 275–291. Each remote
head, file set, file contents, title and body matched the approved
local revision. All 17 upstream workflows passed and all 17 PRs were
open at this check. The smallest spacing across 83 queued submissions
through PR 291 was 74 seconds. PR 275 covers two linked regressions.
The scientific reference and all pin-specific dispositions are unchanged.

## December 27 search, enumeration and stationary starts

Six search, three stereo enumeration and one MMFF draft were verified
separately against 4a80692d. Each corrected regression failed on that
parent and the pin. The paired control passed in each case. Both passed
with the respective patch. All ten Java examples were compiled for Java 8
and replayed against the pin, 2026.12.2, 4a80692d, each isolated fix and
a build including the fifteen previous behavioral proposals. The last
build passed all 549 portable checks with JAR SHA-256
`cc0862ca4508d4027c8d49dfbf03d6da0b6c98ad6398b8761888abeb43c9b7b5`.
The unchanged comparison builds both reproduced 30 failures at the
specified sites for 26 issues. No approval is inferred from these results.

## December 27 stream and numerical support

Eight further proposals were staged for local review. The two stream,
three vector and three angle examples were replayed on the pin, 2026.12.2,
4a80692d, the individual patches and a combined build. The normalization
probe used a two-second external timeout. The vector tail comparison
included standard error. The combined JAR with SHA-256
`695aa3b69a957a4239e132535990d9ac532429561b73abbaea5a746ebcb9a4ed`
passed 578 portable checks. Both unchanged comparison builds reproduced
the 38 required failures at their specified sites for 34 findings.

## December 27 parser, length and ring controls

Four IDCode, two length and two ring changes were checked independently
and together. Their Java examples were run on three unmodified builds,
the isolated patches and the combined JAR with SHA-256
`1da75c53909a310ba313e5cc7244b37cb9f6b070cf8045d41856e3cea7a094be`.
The first-read timing example was supplemented by a controlled pause
inside the second resource stream. With the two documentation controls
included, all 604 portable checks passed on this JAR. Both unchanged
comparison builds reproduced 46 failures for 42 findings. The ring
Javadoc change was separately checked for identical bytecode.

## December 27 indexed matching, charge and geometry

Five indexed search changes, a charge proposal and a separate angle
reduction passed isolated checks. Seven examples ran on the pin,
2026.12.2, 4a80692d, isolated patches and combined candidates. The
combined JAR including the angle reduction has SHA-256
`32da1393f5e1d13d4f5a8de399b597f6115d056efad3fc243e0f8a1b83ad6209`
and passed 637 portable methods. Both unmodified comparison builds
reproduced 53 differences for 49 findings. The bond-length documentation
change has a separate unchanged-output example. Its two compiled classes
were byte-identical to their parent versions.

### Stereo, tautomer enumeration and oxidation states

Five drafts cover seven findings. The fenced Java examples were compiled for
Java 8 and replayed on the pin, release, snapshot, isolated changes and combined
build. The three tautomer corrections are proposed together. Testing reverse
transfer and isotope relocation together exposed 32 invalid cases in 3,714 checks. The [joint
evaluation](canonizer-util.md) retained the existing reachable pairs and
reduced one-way starts from 1,304 to 631. Of these, 46 were newly exposed.
Review is still needed. The combined JAR passed 656 portable tests with SHA-256
`4d4cc9bb8784f78401c0f9c352f3155ffdb1e361a8d92d26e9b06e8c224e96a6`.

### Atom functions, 3D editing, stereo, isotope and hydrogen updates

Twenty-four drafts were reproduced on the three unchanged builds and on
individual and cumulative fixes. The combined snapshot JAR with SHA-256
`7655fda9ca580cd1b23402754b057e6b4c1a3aa4cff9d7882e87f6411ebda514`
passed all 722 portable methods. The two unchanged comparison builds each
retained 84 failing outcomes for 80 outstanding findings and related checks.
The five Canonizer drafts include a partial relative-group correction.
Its [residual cases](canonizer-api.md) remain open. Review the metal hydride
effects on [atom list identities](atom-functions.md) and the untested
[serialization combinations](molecule3d.md) before adoption.

### Masked copies, stereo helpers and name lookup

Ten new drafts passed five-build example replay including the isolated
correction. Graph-003 was also reproduced on a larger mixed fragment.
The equivalent unpublished patch was omitted from the queue because PR 290
already covers it. The cumulative snapshot with JAR SHA-256
`36148deeee4d54523cbb57ec7e53fe5caf264d89e9b72c25e028534b62011503`
passed 751 portable methods. See the [proposed ESR exception](graph-esr-merge.md)
and [coordinate-free copy cost](stereo-edit.md) before approval.

### PDB assembly, atom maps, enumeration and arrays

Thirteen additional drafts were replayed individually. Seven address PDB
assembly. The detached then joined case was retested with the covalent bond
change alone after guarding temporary markers. The cumulative build includes
the marker lifetime change before the covalent bond change. Hydrogen map
tracking was compared over 640 masked copies. See the [enumeration limits](tautomer-state.md)
and [array contracts](array-utilities.md) for boundary conditions.
Cumulative JAR SHA-256 `f9a2f7aac9e36f92ba9c4fa2427e9f18a9ea6a56a9321d90c73bdd106c622ef1`
passed 784 portable methods.

### PDB entries, functional groups, rotation and force fields

All fifteen changes were tested separately against the snapshot. Together
with the preceding proposals, JAR SHA-256
`51feaa81f82a629d2fa3b17e891e4f31d2a7839a8f7ae1638683e8486306ab18`
passed 832 portable checks. The [MMFF input](mmff-inputs.md) comparison
found 672 incorrect methanol energies in 720 orderings before correction
and none afterwards. The [functional group](functional-hierarchy.md)
comparison checks optimal assignments separately from dictionary lookup.
These experiments leave compatibility and scientific review open.

### mmCIF, pose proposals, optimization, drawing and reaction classification

The cumulative JAR with SHA-256
`083ff2fd278ffc62cf7d28eede0c6763dc73ea676234cdbcb14c502e281c5114`
passed 877 portable checks. Each of the 18 additional changes was tested
in isolation. For reaction-009 the fresh classifier is important, because
reaction-007 affects the result returned after an early error. Debug output
was confined to a disposable working directory for the unchanged classifier.
Legacy serialized arrows lack coordinates. See [drawing objects](drawing-objects.md)
for the fallback and [reaction classification](reaction-classification.md)
for the proposed new return code.

### Reaction operations, force fields, depiction and files

Thirty-two proposals were checked separately, then together with the
preceding changes. Candidate JAR SHA-256
`95bdc0edb12dda8f1a54ba04283275d47f389663aed890b5ac1c2667c6a77785`
passed 956 portable methods. See [transformations](transformations.md) for
the filter redesign and [torsion boundaries](torsion-seams.md) for shared
roles and the spline seam. Review changes to the DWAR projection order,
the reaction count representation and the protected search callback.

### Markush groups, file readers, mapped reactions and spatial methods

Twenty-one isolated proposals were combined with earlier changes.
JAR SHA-256 `c780ce7845cc10ffffac66af21ecb90768690188c7a0d76d58f09c2609940a52`
passed 1,014 portable checks including the already merged carbon dioxide
correction. The Markush proposal was revised to avoid mutation of reused
substituents. Review [stereo limitations](markush-enumeration.md),
[coordinate and encoding conventions](mol2-entry.md) and the additional
participant scan in [reaction-012](reaction-state.md).

### Fingerprint trees, density grids and stereo drawing

Eleven isolated changes were added to the cumulative snapshot build.
JAR SHA-256 `1dcd51280e65f749d1b7883cfa93f0060d144fda73cca54324a6fee5115a67f0`
passed 1,043 portable checks. Each draft example was also run separately
on all three unchanged builds, its own patch and the cumulative build.
See [the structure source policy](fingerprint-tree.md), [output holders](rf-density.md)
and [shared Fischer bonds](stereo-bond-projections.md) for remaining limitations.

### Fragment search, point vectors and pose derivatives

The cumulative snapshot JAR with 21 additional proposals has SHA-256
`97131cee094fe509dc232de468dab9d5c531374f09d674858fe2767bfeeb8ddb`.
It passed all 1,091 portable checks. Each example also ran on the pin,
release, snapshot, isolated change and a cumulative build. Review
[point encodings and coupled orientation fixes](pharmacophore-vectors.md)
and [optimizer paths](flexible-geometry.md) before submission. The
[branched search extension](common-substructure.md) identified additional
misses beyond the path and cycle controls.

### Branch alternatives, product search and integer storage

Ten additional proposals were combined in snapshot JAR SHA-256
`261bf9f3e336b8ae8dbb051ad7573dcfebf9bfe3eba299c93c4bca819db5e07e`.
The cumulative build passed all 1,121 portable checks. Both comparison
revisions reproduced the newer product mode failure at check:45.
Review [the branching cost](mcs-candidate-growth.md), [mapping and isotope
semantics](subreaction.md) and [mutable array lookups](integer-buffer.md).

### Fragment masks, enumeration and reaction row selection

Fourteen additional proposals were tested in cumulative JAR SHA-256
`$(awk 'END{print $1}' .cache/dec27/combined99.log)` with 1,160 portable passes.
The full atom generator examples were run sequentially with 4 GiB
heap and default capacity. See [memory cost](fragment-generators.md),
[record compatibility](fragment-bit-array.md), [changed adaptive searches](generator-state.md)
and [required row key rebuilding](reaction-rows.md).

### SD field projection, allene groups and fragment cache behavior

The cumulative snapshot build with six further proposals passed 1,182
portable checks. JAR SHA-256
`dc367153866aef967e5928502a8edfdfc81483ec47a3b518e228d7f31d7b98a2`.
The examples ran on the three unchanged builds, each isolated patch
and cumulative changes. The parallel export example compares the
final processed count independently of temporary directory names.
See [cache behavior](rigid-fragment-state.md), [record handling](sd-writer.md)
and [stereogroup controls](reaction-allenes.md).

### Generic reaction products

The cumulative snapshot with five additional behavior changes passed
1,199 portable checks. JAR SHA-256
`681b9d135761277ed9d764484cb064d991ec2bbec44f45aa1c28e66f5a56588c`.
The [reaction trials](reactor.md) include parent, isolated and combined
examples. The constructor documentation proposal leaves class bytes
unchanged and is excluded from the count of behavioral discrepancies.

### Pending racemization and reaction mapping

Both proposals were replayed on the cumulative snapshot. All 1,210
portable checks passed. JAR SHA-256
`2999ca98603a4093eb04f4d8d1dfd02098f40e15698351eb0e8051e61091e845`.
Examples were checked against the pin, release, snapshot, isolated
patches and this combined build. See [relative groups](racemate-state.md)
and [participant edits](mapping-readiness.md).

### Descriptor fragments, distances and isotope geometry

Eight additional isolated proposals were checked against the three
unchanged builds and the cumulative snapshot. All 1,233 portable tests
passed together. JAR SHA-256
`5691a5e19efea5e34e246adae7549b9eb26fb028bc5abb0a4f098adb3ba52459`.
See [linker decisions](subgraphs.md), [distance calculations](distance-bins.md)
and the [isotope and torsion controls](fragment-geometry.md).

### Relative axes, conformer rules and node storage

The cumulative snapshot passed 1,272 portable checks with twelve new
proposals. JAR SHA-256
`8bceaeeefd724577c1579fdb87814e6615f62e4538df4bd428e1a0cdecc5482f`.
The examples ran on pin, release, snapshot, isolated and cumulative
builds. See [mixed](mixed-axis-identity.md) and [axis-only](bond-axis-identity.md)
groups, [conformer changes](self-organization.md) and [point storage](point-node.md).

### Structural counts, file selection, numerical and geometric controls

The 29 additional proposals passed all 1,354 portable checks in the
cumulative snapshot. JAR SHA-256
`68b027cc3336e40d47d65cb43590f43670d6bc460be5f5ea76b2fdc655c8ddf2`.
All examples were checked on the pin, release, snapshot, corresponding
isolated candidates and a cumulative build. The locale example used
Turkish JVM settings. The MOL2 example used fresh working directories.
[Functional groups](extended-group-functions.md) and [distance rules](distance-rules.md)
record the proposed scientific boundaries.

### December 31 numerical fitting

The unapproved numerical-001 draft was pooled with numerical-002
and numerical-003 in numerical-group-001. All three edits affect
NumericalRecipes. The private pivot tests are additional controls.
The volume of failing fits counts examples of the two causes.
