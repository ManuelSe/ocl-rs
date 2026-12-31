# Grouped upstream review · 27 December 2026

After PR 298, 266 of the 585 drafts were combined into 109 proposals.
319 were retained individually. There are 428 review decisions, 157
fewer than before. The 24 open and 86 merged records were preserved.

## Selection and review

The [earlier worksheet](review-calibration.md#merge-compatibility-and-proposal-size)
identified candidates by file and test class. The final groups below
were selected by behavior. Changes to the same class can still need
separate decisions. For example, a change to atom mapping and a
correction to a reaction drawing should be reviewed independently.

The local app opens the relevant section for old finding links.
Each combined draft has one diff, numbered sections, separate Java
examples and the highest impact rating among its members. Earlier
browser edits can be downloaded in the relevant section. Each
combined revision requires its own approval. Individual approvals
cannot be submitted for superseded drafts.

**Hold molfile-003.** The original draft conflicted with
[PR 280](https://github.com/Actelion/openchemlib/pull/280) in
MolfileParser. Approval attempts display a warning and are rejected by
the server. Publication is also blocked. After resolution of PR 280,
rebase, verify the allene and substitution cases together, and review
the replacement revision before removing the hold. A change in the
GitHub status alone cannot release this draft.

## December 29 compatibility check

The [merge checker](../scripts/review_merges.py) takes a local repository,
an exact upstream SHA and a JSON object mapping names to commit hashes.
It uses temporary Git objects and leaves the refs and working tree alone.
Use `--hold molfile-003 io-006` only to reproduce the original conflict.
An unexpected conflict or a stale exception fails the check.

At upstream `46b34fc3`, the 76 open and 375 pending revisions had 761
pairs with overlapping paths. Only the two resets added immediately
after the hydrogen map reset conflicted. In the revised allene patch
`01612e1c` the independent stereo reset runs immediately before that
line. No change to PR 280 was needed. All 451 revisions merged cleanly
against upstream and both aggregate orders produced tree
`d6c9778a381c6fa03026be523b7d4100972988f8`. No overlapping pair conflicted.

The Java example printed false on the parent and true on both the
isolated patch and the integrated build. Three of seven allene tests
failed on the parent. All seven passed on both builds. The combined
JAR matched all 2,374 portable corrected outcomes, 36 pilot observations
and 52 state traces. This covers these revisions and tests only. Recheck
new upstream edits, draft changes and possible semantic interactions.
The [approval hold](https://github.com/Actelion/openchemlib/pull/280)
remains active. Both the browser warning and server rejection were tested.

## Second grouping on December 29

The 31 individual drafts below were combined into 15 additional groups.
That leaves 359 pending proposals including 109 groups. All 513 findings
remain accessible by their individual identifiers. No approved patch was
regrouped. The 435 open and pending heads included 730 pairs changing
common files. All merged cleanly against the same base and the aggregate
tree above was reproduced in both orders.

All 62 focused regression and control runs passed. The 31 snippets were
run on parent, isolated and combined code. In interaction-007, correcting
the endpoints changes the fitted curve, so the combined sum of squares
is 1.5 × (3.6 / 9.4)², or 0.220009. The separate residual correction
alone prints 0.138814. The draft distinguishes both results. The other
30 corrected examples matched their individual results.

All 15 grouped approvals were tested in a temporary queue with rejection
of superseded revisions. The offline and live views were tested at 390
and 1,430 pixels, including both sorting directions and every pending
confidence explanation. The PR 280 hold was retested.

| Group | Members | Change |
| --- | --- | --- |
| smilemath-group-001 | smilemath-001, smilemath-002 | Avoid intermediate overflow in Smile integer reductions |
| treewalk-group-003 | treewalk-003, treewalk-004 | Distinguish empty and disconnected tree walker fragments |
| scaffold-group-001 | scaffold-001, scaffold-002 | Preserve ring scaffolds with larger rings and explicit hydrogens |
| force-group-019 | force-019, force-020 | Keep MMFF energy reports consistent with their terms |
| interaction-group-006 | interaction-006, interaction-007 | Use the intended knot and observation ranges in spline fitting |
| bytevec-group-003 | bytevec-003, bytevec-004 | Keep ByteVec equality and hashing consistent |
| intarray-group-001 | intarray-001, intarray-003 | Preserve IntArray contents at capacity boundaries |
| mmcif-group-002 | mmcif-002, mmcif-004, mmcif-005 | Preserve mmCIF items and multiline values across formatting changes |
| pdb-group-011 | pdb-011, pdb-012 | Apply the water placement checks to the intended candidates |
| subflex-group-001 | subflex-001, subflex-002 | Keep point annotations when selecting flexophore fragments |
| doublevec-group-001 | doublevec-001, doublevec-002 | Use all current vector entries in DoubleVec distance calculations |
| wmf-group-001 | wmf-001, wmf-006 | Preserve WMF text across byte values and drawing overloads |
| wmf-group-003 | wmf-003, wmf-004 | Respect path coordinates and dashed strokes in WMF drawings |
| molfile-group-004 | molfile-004, rxn-004 | Accept case variations in V3000 molecule and reaction records |
| mol2-group-003 | mol2-003, mol2-004 | Preserve field boundaries and atom types in MOL2 output |

## December 27 verification

The local review repository contains one commit per group on parent
4a80692d. For each group the changed Java files were compiled against
the parent. Each member's regression and paired control were run with
the grouped classes, giving 532 passing method executions. Tests
that reconstruct their classpath in a child JVM required packaging
the changed classes in the test JAR. A classpath overlay alone loaded
the original class in those children.

Each of the 266 Java snippets was run on its parent, individual
patch and group. The two patched results agreed. Temporary path,
memory and timing messages were excluded from comparisons of the
relevant counts. Four-H SMARTS limitations remain as recorded in the
[hydrogen study](smarts-hydrogen.md). The atom list and hydrogen
fixes are now in one patch. The prior order dependency between
the two isolated revisions is superseded by this joint review.

The three conflict groups for docking, mapping and array formatting
include explicit resolutions. The remaining 427 eligible proposals
and the 24 open heads were integrated in both forward and reverse
lexicographic order of identifiers. Both produced Git tree
`e1ae78f0d0dce1c4ab123b089f4c554f33762a0f`. A fresh offline Maven
package passed. The candidate run with `--outstanding molfile-003`
matched all 2,374 portable outcomes, 36 pilot cases and 52 state
traces. The blocked change was excluded throughout this integration.
This tests those combinations on one base. It cannot guarantee future
upstream compatibility, every subset or independent scientific review.

## Review identifiers

| Group | Original drafts | Proposed title |
| --- | --- | --- |
| smiles-group-010 | smiles-010, smiles-011 | Preserve atom lists and attached hydrogen counts in automatic SMARTS mode |
| docking-group-009 | docking-009, docking-010, docking-011 | Use the supplied reference and mapped candidate bonds for MCS docking |
| mapper-group-001 | mapper-001, mapper-004 | Respect vetoed pairs and isotope labels when extending reaction mappings |
| arraycalc-group-008 | arraycalc-008, arraycalc-010 | Keep ragged integer rows aligned across the full signed range |
| phesamath-group-005 | phesamath-005, phesamath-006 | Correct acceptor direction derivatives for terminal and branched sites |
| rdfile-group-001 | rdfile-001, rdfile-002, rdfile-003, rdfile-004, rdfile-005, rdfile-006, rdfile-007 | Keep RDfile records and their data fields separate during parsing |
| abstractparser-group-001 | abstractparser-001, abstractparser-002, abstractparser-003 | Handle compressed streams and text encoding in AbstractParser |
| alignmentshape-group-007 | alignmentshape-007, alignmentshape-008 | Correct the rotation axis and center in flexible overlap gradients |
| arraycalc-group-002 | arraycalc-002, arraycalc-003 | Avoid overflow and truncation in percentile midpoints |
| arraycalc-group-004 | arraycalc-004, arraycalc-005 | Compare ragged arrays and repeated values during deduplication |
| arraycalc-group-009 | arraycalc-009, arraycalc-011 | Preserve ragged row lengths when filling and converting arrays |
| atomedit-group-001 | atomedit-001, atomedit-002, atomedit-003 | Preserve isotope and valence information during label edits |
| atomfunc-group-002 | atomfunc-002, atomfunc-003 | Account for explicit hydrogens when classifying amines and amides |
| bitsettree-group-002 | bitsettree-002, bitsettree-003 | Respect result limits and direct iteration in BitSetTree |
| bitsettree-group-005 | bitsettree-005, bitsettree-006 | Keep fingerprint searches complete across columns and empty branches |
| bytevec-group-001 | bytevec-001, bytevec-002 | Treat ByteVec entries as eight bits in counts and binary output |
| canonical-group-005 | canonical-005, canonical-006 | Normalize equivalent relative and mirror configurations consistently |
| cdx-group-007 | cdx-007, cdx-008, cdx-009 | Preserve bond orders and wedges when importing CDXML bond displays |
| cdx-group-010 | cdx-010, cdx-012 | Handle missing and irregular CDXML atom coordinates |
| compoundfile-group-003 | compoundfile-003, compoundfile-004, compoundfile-005 | Recognize compressed compound extensions in filenames and file filters |
| compoundfile-group-006 | compoundfile-006, compoundfile-007, compoundfile-008 | Refresh extension filters and their descriptions after changes |
| dative-group-001 | dative-001, dative-002 | Preserve metal coordination when parsing reaction and isomeric SMILES |
| depiction-group-004 | depiction-004, depiction-005 | Honor the current font and render context when drawing labels |
| depictview-group-001 | depictview-001, depictview-005 | Preserve the requested scale in depiction transformations |
| descrouting-group-002 | descrouting-002, descrouting-003 | Correct duplicate descriptor entries and fingerprint display names |
| disthist-group-001 | disthist-001, disthist-002 | Preserve median positions and fractional distance histogram weights |
| divergence-group-001 | divergence-001, divergence-002 | Account for unmatched support in sparse probability divergences |
| dwar-group-001 | dwar-001, dwar-002, dwar-003 | Write DWAR structures and optional column properties consistently |
| dwar-group-005 | dwar-005, dwar-006 | Read DWAR rows using only the fields present in each record |
| dwar-group-008 | dwar-008, dwar-009 | Handle optional DWAR headers and close failed inputs |
| endian-group-001 | endian-001, endian-002 | Respect byte boundaries and length checks in LittleEndianDataInputStream |
| enumeration-group-001 | enumeration-001, enumeration-003 | Preserve fixed and relative stereo constraints in isomer enumeration |
| extfunc-group-003 | extfunc-003, extfunc-004 | Check the full carbon skeleton and the intended nitrogen valence |
| extfunc-group-005 | extfunc-005, extfunc-006 | Recognize isocyano groups and carboxy carbons by their neighbors |
| extfunc-group-007 | extfunc-007, extfunc-008, extfunc-009 | Correct functional group and aliphatic ring counts |
| flexmatch-group-001 | flexmatch-001, flexmatch-002 | Refresh flexophore match settings when the matching context changes |
| flexmatch-group-005 | flexmatch-005, flexmatch-006 | Keep partial and single-point flexophore matches aligned with atom colors |
| frag3d-group-001 | frag3d-001, frag3d-002, frag3d-003 | Use all current exit vectors when aligning 3D fragments |
| fraggen-group-001 | fraggen-001, fraggen-002, fraggen-003 | Preserve rooted and size-one results during fragment enumeration |
| fragsearch-group-001 | fragsearch-001, fragsearch-002, fragsearch-006 | Recompute fragment hits with the requested order and score cutoff |
| fragsearch-group-004 | fragsearch-004, fragsearch-005, fragsearch-008 | Keep synthon atom and ring references valid during assembly |
| hassembly-group-001 | hassembly-001, hassembly-002, hassembly-003 | Handle isolated atoms and failed previews during hydrogen placement |
| hidden-group-001 | hidden-001, hidden-002 | Protect hidden pharmacophore point state when copying or querying indices |
| hidden-group-003 | hidden-003, hidden-004 | Keep hidden point indices valid after node swaps |
| histogram-group-001 | histogram-001, histogram-002, histogram-003 | Reset histogram counts and keep values inside the requested range |
| histogram-group-004 | histogram-004, histogram-005, histogram-007 | Keep automatically sized histograms and their frequency tables consistent |
| hose-group-001 | hose-001, hose-002 | Account for explicit hydrogens during HOSE code generation |
| idparser-group-001 | idparser-001, idparser-002, idparser-003 | Respect IDCode offsets and coordinate fields when decoding |
| interaction-group-004 | interaction-004, interaction-005 | Assign interaction types consistently with explicit hydrogens and aromatic rings |
| intvec-group-001 | intvec-001, intvec-002, intvec-003 | Keep IntVec bit and byte writes within their intended range |
| intvec-group-004 | intvec-004, intvec-005, intvec-006 | Keep IntVec comparisons and cached hashes consistent after edits |
| intvec-group-008 | intvec-008, intvec-009 | Preserve dense IntVec data during text serialization |
| intvec-group-010 | intvec-010, intvec-011, intvec-012, intvec-013 | Avoid overflow and sign loss in IntVec norms and similarity calculations |
| intvec-group-014 | intvec-014, intvec-015, intvec-016, intvec-017 | Use all packed entries when comparing IntVec fingerprints |
| markush-group-001 | markush-001, markush-002 | Validate Markush attachments and empty substituent sets |
| matrix-group-003 | matrix-003, matrix-004 | Preserve numeric values in matrix conversions |
| matrix-group-005 | matrix-005, matrix-006 | Check dimensions and non-finite entries in matrix comparisons |
| matrix-group-011 | matrix-011, matrix-012, matrix-013 | Respect requested labels and separators in matrix output |
| mcs-group-001 | mcs-001, mcs-002, mcs-003 | Return MCS mappings and scores for the current input and selected bonds |
| mcs-group-005 | mcs-005, mcs-006, mcs-007 | Preserve eligible branches and query restrictions in MCSFast |
| mmcif-group-003 | mmcif-003, mmcif-006 | Accept missing optional mmCIF status and atom site fields |
| mmp-group-015 | mmp-008, mmp-009, mmp-015 | Preserve names, decimal values and PNG images in MMP JSON |
| mol2-group-001 | mol2-001, mol2-002 | Preserve coordinate signs and decimal points in MOL2 output |
| mol2-group-005 | mol2-005, mol2-006 | Handle record ranges and comments during MOL2 import |
| moldisthist-group-001 | moldisthist-001, moldisthist-002 | Preserve atom and node data when copying MolDistHist |
| moldisthist-group-003 | moldisthist-003, moldisthist-004 | Keep mandatory points and distances aligned in flexophore visualizations |
| moldisthist-group-007 | moldisthist-007, moldisthist-008, moldisthist-009 | Preserve the intended visualization and atom indices when copying flexophores |
| moldisthist-group-010 | moldisthist-010, moldisthist-011 | Restore coordinates and atom indices when decoding flexophore visualizations |
| moledit-group-001 | moledit-001, moledit-002 | Preserve ring geometry and alternating bond orders in ring edits |
| molgrid-group-001 | molgrid-001, molgrid-002 | Keep grid membership and neighbor distances consistent after atom moves |
| mutator-group-004 | mutator-004, mutator-005 | Delete explicit hydrogens and detached fragments before scoring mutations |
| names-group-001 | names-001, names-002, names-003 | Correct substituent lookups across aliases and locales |
| pdb-group-007 | pdb-007, pdb-008 | Keep metal coordination and solvent assignments independent of atom order |
| pdb-group-009 | pdb-009, pdb-010 | Preserve covalent connectivity during PDB ligand extraction |
| pdb-group-013 | pdb-013, pdb-014 | Keep PDB reference and caveat records in their own fields |
| ppnode-group-001 | ppnode-001, ppnode-002, ppnode-003 | Preserve pharmacophore node data across copies and serialization |
| ppnode-group-005 | ppnode-005, ppnode-006, ppnode-007 | Validate packed pharmacophore interaction identifiers and counts |
| ppoint-group-002 | ppoint-002, ppoint-003 | Support aliphatic pharmacophore points during decoding and rotation |
| pptriangle-group-001 | pptriangle-001, pptriangle-002, pptriangle-003 | Correct triangle alignment and skip degenerate pharmacophore matches |
| precision-group-001 | precision-001, precision-002 | Distinguish missing values and signed infinities in Smile comparisons |
| ptree-group-002 | ptree-002, ptree-003, ptree-011 | Keep partial and zero-score pharmacophore tree matches separate |
| ptree-group-004 | ptree-004, ptree-005 | Count each pharmacophore subtree node once during traversal |
| reaction-group-008 | reaction-008, reaction-009 | Size reaction classification storage for fragment counts and mapping numbers |
| reaction-group-013 | reaction-013, reaction-014 | Compare alkene and allene reaction centers in mapping order |
| reactionindex-group-001 | reactionindex-001, reactionindex-002, reactionindex-003 | Count reaction index keys consistently and preserve their encoded width |
| reactor-group-002 | reactor-002, reactor-003 | Keep mapped product bonds and racemized atoms aligned during reaction assembly |
| rescale-group-001 | rescale-001, rescale-002 | Respect requested ranges and vector directions during Smile scaling |
| rigidfragment-group-002 | rigidfragment-002, rigidfragment-003 | Complete cache exports and allow fragment cache reloads |
| ring-group-001 | ring-001, ring-002 | Keep ring membership and shared bond sizes consistent |
| rotation-group-002 | rotation-002, rotation-003 | Select valid torsion references near terminal and linear groups |
| rxsearch-group-001 | rxsearch-001, rxsearch-002 | Honor strict and stereo-free reaction search modes |
| search-group-002 | search-002, search-003 | Validate search criteria and reject undefined similarity thresholds |
| search-group-006 | search-006, search-007 | Report search progress against the full input while workers are running |
| selforganizer-group-004 | selforganizer-004, selforganizer-005, selforganizer-006 | Apply distance corrections symmetrically and handle coincident atoms |
| shape-group-006 | shape-006, shape-007 | Preserve directions and the full rotation during shape alignment |
| shredder-group-001 | shredder-001, shredder-002, shredder-004 | Respect the requested fragment size and reset repeated enumerations |
| smilecorr-group-001 | smilecorr-001, smilecorr-002, smilecorr-003 | Avoid overflow and sign errors in Smile correlations |
| smilemath-group-003 | smilemath-003, smilemath-004, smilemath-005 | Preserve numeric range in Smile vector calculations |
| smileroot-group-001 | smileroot-001, smileroot-002 | Handle exact roots and keep solver tolerances fixed |
| srsearch-group-001 | srsearch-001, srsearch-002, srsearch-003 | Prepare both sides of reaction searches and compare mapped neighbors only |
| statistics-group-001 | statistics-001, statistics-002, statistics-003 | Preserve histogram bounds and reset outlier counts in StatisticsOverview |
| statistics-group-004 | statistics-004, statistics-005, statistics-006 | Correct negative summary values and percentile endpoints |
| subgraph-group-002 | subgraph-002, subgraph-003 | Keep subgraph index equality and hashing consistent |
| svg-group-001 | svg-001, svg-002, svg-003 | Keep SVG text and element identifiers stable across serializations |
| svg-group-005 | svg-005, svg-006 | Respect the drawing origin and direct transformations in SVG output |
| synthon-group-001 | synthon-001, synthon-002, synthon-003 | Preserve synthon orientation and attachment stereochemistry during assembly |
| treewalk-group-001 | treewalk-001, treewalk-002 | Reset tree walker state and honor occupied atoms during repeated searches |
| vizhelper-group-001 | vizhelper-001, vizhelper-002, vizhelper-003 | Keep flexophore points aligned during centering and merging |
| volumegaussian-group-001 | volumegaussian-001, volumegaussian-002, volumegaussian-003 | Preserve volume centers and shifts when coordinates change |

## File ownership

The [molfile](molfile-streams.md) and [reaction](reaction-isotope-files.md)
file overloads share a single proposal, molfile-group-005. This adds
molfile-005 while superseding the unsubmitted rxn-003. Both original
reproductions and four focused runs passed on the pooled code. In the
435-head integration all 734 overlapping pairs were clean and both orders
gave tree `7c5fd17cd9904ec9a64a05e77c1e398929a2f148`. Its JAR matched
all 2,377 portable outcomes.

The local publication service checks the upstream parent and overlapping
pending and open revisions again before pushing an approved branch.
Changed or untracked heads from this account touching the same files
require review. Each overlapping pair is tested in both orders against
current upstream. A simulated conflict, a changed head and an untracked
overlapping head were all blocked. The 65-second minimum delay remains.
This cannot exclude later upstream changes or behavioral interactions.

## Search, docking and additional groups

The reaction search group replaces rxsearch-group-001. The old link
opens the new group. The docking examples distinguish current energy
from its derivative. The search worker corrections share one proposal
across the two engines. The final eight groups cover
19 pending members. PR 324 remained separate. The 24 examples in
these ten groups matched the isolated fixes and all 48 focused checks
passed. The unmodified angle constructor printed its first line and
then timed out after two seconds as expected.

At upstream `46b34fc3`, 76 open heads and 355 drafts included 681
overlapping pairs. The pair checks and both orders of the full set
passed, reproducing tree `1cbc8658864ee48ecf1939908be65dc9962b6058`
from the 442-head run before the last consolidation. All 76 open
GitHub heads matched. Both browser widths showed the 523 individual
assessments. The approval hold was checked in the browser and server.

| Group | Members | Change |
| --- | --- | --- |
| rxsearch-group-004 | rxsearch-004, rxsearch-001, rxsearch-002 | Check reaction participants in exact and stereo-free searches |
| docking-group-013 | docking-013, docking-015 | Use current pose coordinates and unscaled derivatives for docking strain |
| oxidation-group-001 | oxidation-001, oxidation-002, oxidation-003 | Prepare oxidation states consistently and count hydrogen once |
| angle-group-001 | angle-001, angle-002, angle-003 | Use circular differences and bounded normalization for angles |
| reactor-group-001 | reactor-001, reactor-004 | Return empty arrays when no reaction products are requested or available |
| reaction-group-015 | reaction-015, reaction-012 | Read current atom mappings after reaction participants are edited |
| depictview-group-002 | depictview-002, depictview-003, depictview-004 | Keep scale and placement consistent across ExtendedDepictor view updates |
| graphedit-group-001 | graphedit-001, graphedit-003 | Preserve endpoints and tetrahedral configuration in masked copies |
| search-group-005 | search-005, search-008 | Respect match limits and wait for all structure and reaction search workers |
| stereobond-group-001 | stereobond-001, stereobond-002 | Preserve stereo when existing wedges are removed or redrawn |

## ODE rows and structure selection

The proposal ode-group-001 covers ode-001 and ode-002. Both examples
and four focused regression and control runs passed on the pooled code.
This changes one legacy parser. The DWAR implementation is untouched.
The other proposal, phesa-table-001, covers two lookup failures in
the same overlap calculation. The 357 drafts and 76 open heads at this
checkpoint gave 681 overlapping pairs and no conflicts in either
order. The combined tree `85a888c2221ac4e3ad2009115961a090062684df`
also matched the 434-head run with the two ODE patches applied separately.

## Receptor, conformation and graph checks

The four additional proposals cover a compact receptor grid, multiple
planes, ring traversal and list filtering. At upstream 46b34fc3 all
437 open and pending heads applied together. All 689 overlapping pairs
were clean. Both aggregate orders gave tree
`86454ffe0492940d2466e213e815ab2f6b63f43a`. The same tree matched 2,453
portable comparison outcomes. There were 361 pending decisions covering
530 findings. Both sorting directions and all 530 assessments were
checked in the browser at 390 and 1,430 pixels. The PR 280 hold remains.

## Reaction seeds and similarity queries

At the 440-head checkpoint 76 open changes and 364 drafts were
combined against 46b34fc3. All 691 overlapping pairs merged in both
orders. The independent integration gave the same tree
`3484dd6a38d28ceb6b6ad9b29b612b65559b80d1`.
The search proposal combines both descriptor paths. The PPNode
proposal covers serial scoring and workspace size. Seed numbering
is independent. The existing molfile hold remains in force.

## Drawing, structure and reader consolidation

Six more pairs were combined. Existing individual examples were run
on the original parent, isolated patch and combined pair. All 24
regression and control checks passed on the grouped revisions.

| Group | Original suffixes | Shared review question |
|---|---|---|
| drawing-group-001 | 001, 005 | Can the drawing be restored after saving? |
| drawing-group-002 | 002, 003 | Are dimensions measured at display scale? |
| structurecalc-group-002 | 002, 004 | Are path entries complete and distinct? |
| structurecalc-group-006 | 006, 007 | Are the selected atoms retained on extraction? |
| pdb-group-015 | 015, 016 | Are header dates and transformation records recovered? |
| indexed-group-002 | 002, 003 | Can static fingerprint helpers be used independently? |

Moving from 441 to 435 heads retained tree
`b6fe31591ccc336e04a75afbb1a02d1ed51e0bc3`. The 666 remaining
overlaps merged both ways. After adding five further heads,
all 668 overlaps and both 440-head integrations passed with tree
`3850ea81e335a63dbb4ab687688417e34bb545cd`. The GitHub check
at 09:26 UTC matched all 76 open heads and reported all as mergeable
on 46b34fc3. Neither check guarantees future merges or scientific
agreement. The molfile hold remains active.

## December 29 pair verification

The original batch script tested one direction per overlapping pair
and compared the complete aggregate in both orders. The publication
check also considered both orders against upstream. For the updated
batch script, compare the two direct merge trees and separately
compare each ordering starting at the upstream base. Refuse a clean
merge if the resulting trees differ. A synthetic union merge driver
exercises this condition. The changes and temporary commits stay
in a disposable object directory.

The stricter batch check reproduced the 691-pair reaction checkpoint,
the 666-pair consolidation and the 668-pair chemical space checkpoint
above. Both orders were tested on and off the current upstream base.

## December 29 diagnostic and histogram checkpoint

With 369 pending drafts and 76 open heads, 676 pairs shared paths.
The four pair checks and both aggregate orders passed against 46b34fc3.
The aggregate tree was `7aee233806eb48a17cdf44ac51a3626b2d513348`.
Review sorting and labels covered 544 individual assessments at both
browser widths. The local server refused the test attempts to approve
and publish the held molfile revision.

## December 29 sampling and alignment checkpoint

The 452 individual and previously pooled heads had 680 overlapping pairs.
Consolidation left 449 heads with 678 overlapping pairs including 76
open PRs. Both sets passed all four pair checks and both aggregate orders
on 46b34fc3. Both produced tree `7fe82dd5accd7c2ab473566257d981e712322b26`.
The new groups are alignmentshape-group-011, descriptor-group-005 and
conformergen-group-004. Fourteen grouped checks and their examples passed.
Browser checks covered 551 assessments and the hold on molfile-003.

## December 29 parser checkpoint

The separate mmcif-007 and mmcif-008 edits collided on the compressed
stream selection. The pooled mmcif-group-007 applies locale-independent
suffix matching inside the resource-owning overload and includes
pdb-018 for the corresponding PDB reader. The other group combines
smiles-009 and smiles-012 for SMARTS query bonds. All five examples,
five regressions and five paired controls passed on their groups.
The old individual mmCIF heads must not be submitted together.

On upstream 46b34fc3 the 375 pending and 76 open proposals have 678
overlapping pairs. Both direct orders and both upstream-based orders
matched. Integrating all heads in either order gave the same tree as
the combined Java build, `76e50aa41aef027d840456a4251696d6c72ad83e`.
The browser showed 556 assessments on desktop and mobile and the
molfile-003 hold remained enforced. Nine pending drafts are S3-A.

## December 29 further consolidation

A second pass over pending work identified 15 pools. Two of these
expand earlier groups, preserving the previous identifiers as links.
The three SOM changes and two fractal table changes add two more groups.
The 17 groups cover 39 findings. Each example was run on its parent,
its own correction and the combined group. The 39 regressions and 39
controls passed on the pooled code. The pre-existing fragment reader
example demonstrates the expected EOFException by exiting with it.

On 46b34fc3, 462 heads before these consolidations had 681 overlapping
pairs. The 442 remaining heads had 644 pairs. All four checks per pair
and both integration orders produced no conflicts. Both complete
integrations matched tree `694304493d97508741c29efb2d7eb3e30665a75c`.
The 76 open heads are included. The 366 pending drafts include 145
groups and 221 singles. The 567 member ratings were checked in both
browser layouts. The molfile-003 hold and server guard remain active.
A successful merge makes no guarantee about a later upstream revision.

## December 29 fragment and property groups

Two new groups cover non-overlap masks and MMP property calculations.
Cluster membership extends the flexophore equality group. Fast scoring
extends the tree traversal group. The ten examples and all twenty
regression and control checks passed on their pooled corrections.
Export percentiles and replacement lookup are separate contracts.
Submitted MMP proposals retain their existing review history.

On 46b34fc3, 454 heads and 647 shared-file pairs became 450 heads and
644 pairs. Both direct orders and both orders after integration with
upstream passed for every pair. Both complete orders produced tree
`f46f28f429ed85804f55db28ece98971b9f77e35`. This includes 76 open
proposals. The other 374 consist of 147 groups and 227 singles. Both
browser widths exposed all 579 ratings. The molfile-003 hold was tested
in the browser and on the server. Recheck after any revision changes.

## December 29 mirror and attachment checkpoint

Scaffold numbering and exocyclic indices share one proposal. Aliphatic
ring extraction, terminal groups and linker weights share another. The
nested stereo issue is separate. Five examples and ten regression and
control checks passed after pooling. On 46b34fc3 the 454 proposals with
646 shared-file pairs became 451 with 644 pairs. Both orders matched
tree `7e341b3f8cde479f73b23e52eb52419e8b796eba`.

The stream ownership and text conversion cases share one IOCL draft.
A second review combined 20 existing drafts into nine groups covering
fragment membership, substructure removal, mutation weights, functional
group tables, bond lengths, shape volume, empty trees, matrix validation
and matrix row indexing. All 20 examples and 40 targeted checks passed
on their groups. The 452 heads with 644 pairs became 441 with 604
pairs. Both direct orders, both orders on upstream and both full
integrations passed. Both full orders matched
`c4436833028b862fb3035d57f835392479c33791`.
Of these, 76 are open upstream and 365 await review. Browser checks
covered all 584 pending member ratings at two widths and confirmed
the existing molfile-003 approval block.

## December 29 editor and matrix checkpoint

Editor state and undo share one review. The separate stereo change needs
a chemistry decision. Five examples and ten regression or control methods
were run for the editor state and bundled Smile factorization groups.
The data summary proposal also covers the effect on fitted predictions.
On 46b34fc3, 448 heads with 612 overlapping pairs became 445 with 607.
Both complete orders matched tree `1ecc55a8efd06b3e7db7ec421d12660a07e771ed`.

The standalone MCS proposal and the native archive proposal brought
the total to 447 heads with 607 overlapping pairs. All four pair checks
and both complete integrations passed, matching
`6b1c0a9beddd380a25896ae3d5626c81fc999501`.
This includes 76 open and 371 pending proposals. Eleven pending
proposals are S3-A. Both browser widths showed all 593 member ratings
and the molfile-003 hold still prevented approval. The standalone MCS
test was checked separately on five builds, including the full tree.

## December 29 chemistry view checkpoint

Combining the two JChemistryView drafts reduced 453 heads to 452 and
611 shared-path pairs to 610. Both examples and four tests passed
on the group. The four pair checks and both aggregate merge orders on
46b34fc3 produced no conflicts. The aggregate tree stayed
`ba79e00cf4345101cf6e6a9aa4824f6e9c4d48fc`.
This covers 76 open and 376 pending proposals. Both display widths
showed all 599 pending member ratings and blocked molfile-003.

## December 29 distribution and utility checkpoint

At 46b34fc3 there were 459 heads and 612 overlapping pairs before pooling.
Grouping Gaussian and mixture behavior and grouping brightness and label
contrast left 457 heads. Four member examples and eight checks passed.
The extra label example changed the nitrogen foreground from 3050f8 to
070c24 while the background stayed 3050f8.

| New review | Earlier review | Added finding |
| --- | --- | --- |
| matrix-group-009 | matrix-group-003 | matrix-009 |
| intarray-group-002 | intvec-group-001 | intarray-002 |
| arrayutils-group-003 | arraycalc-group-009 | arrayutils-003 |
| arrayutils-group-001 | arraycalc-group-004 | arrayutils-001 |
| histogram-group-006 | histogram-group-001 | histogram-006 |
| smilearray-group-002 | smilemath-group-001 | smilearray-002 |

All 20 examples and 40 regression and control executions passed on
these six combinations. Older links resolve through group aliases.
Across 76 open and 375 pending proposals, 595 pairs shared paths.
Both direct orders, both orders against upstream and both full
integrations were clean. The final aggregate matched the original
tree `3959d16856391c581d7fb4793e3c5e9622da245f`.
Desktop and mobile reviews covered 606 pending member ratings.
The approval guard for molfile-003 continued to block both paths.

## December 29 example replay

With the new regression, sparse, input and torsion proposals on 46b34fc3,
the first pass checked 460 heads and 595 overlapping pairs. Grouping
boxcox-001 with pls-002 retained 595 pairs on 459 heads. Both group
examples and four selected methods passed. Explicit zero and omitted
lambda also passed through the full combination using both strings and
files. All four pair orders and both complete merges agreed with the
unpooled tree `7a31331116de05b84797265c6efbc95f36648a9b`.
The app showed 615 individual ratings and retained the molfile-003 guard.

For this snapshot, the 76 open and 383 pending bodies supplied 712
example programs. Each was compiled as Java 8 against parent 4a80692d
and run in fresh temporary directories, first with the proposal’s files
compiled over the parent, then with the full combined JAR. A second
program in the highlight example and both programs in flexophore-002
were included. The slow MCS example reached the initial 40-second
timeout on both sides. With a 110-second limit both runs finished and
reported one result followed by zero.

* 704 matched exactly on exit code, standard output and standard error.
* Four differed in source line numbers in stack traces. The exception
  types, messages and methods matched. These were fraggen-004,
  arrayrows-001, enumeration-002 and rxn-006.
* Three fragment examples differed in the reported megabytes of memory.
  The rigidfragment-002 log differed in the temporary folder and duration.
* The four nonzero exits on both sides were the intended invalid-state,
  inconsistent-row, overflow and EOF exceptions. No timeout was counted
  as agreement.

This checks the published examples and the drafts as of that snapshot.
It does not exclude interactions on other inputs or new upstream changes.

## December 29 through 461 proposals

Both directions on the parent and both after integration with 46b34fc3
were checked for all overlapping pairs. Each consolidation was required
to preserve the complete source tree. All 76 open heads still matched
the tested commits at the 11:57 UTC check.

| Review change | Proposals | Overlapping pairs | Joint examples / checks |
| --- | ---: | ---: | ---: |
| Enumeration and count guard | 464 → 463 | 599 → 597 | 2 / 4 |
| Six groups of earlier drafts | 463 → 457 | 597 → 576 | 17 / 34 |
| Sketch reader after additional findings | 462 → 461 | 579 → 577 | 2 / 4 |

The first two rows retained tree b983d1cc8513f1170fd0154ef4595f4085d288b0.
The six groups cover substructure exclusions, MMFF reports, flexophore
atom indices, Molecule3D selections, fingerprint searches and SVG styles.
The last row retained aad796bfba20e7755bc51a2672bf4a4ab3949f82.
Keep the Sketch writer separate because the reaction coordinate range
is independent of the reader. All three stages merged without conflicts.
The approval hold on molfile-003 remains in force.

## December 29 transfer and enumeration review

The two-pair extension was included in the existing stereo proposal.
Its score stayed S2-B. The two examples now give 8/4/0 and 32/10/0
for permutations, identities and unresolved products. The overflow
example still throws the intended ArithmeticException. With this
revision the 461 proposals passed 577 overlapping pair checks in all
four directions. The combined tree was 0b3aeacb8bec604ec58fdae1d0987d136dd656e2.

After the clipboard and neural changes the 464 proposals had 578
overlapping pairs. Combining the clipboard corrections reduced these
counts to 463 and 577. Five further groups cover mutation cleanup,
reaction participant state, integer formatting, stereo helpers and
RF scoring. This left 458 proposals and 556 pairs. The two historical
formatting patches conflicted before their earlier consolidation.
The reconciled formatting group was used for this extension. Both
rounds retained tree 77fdca2bd59e651b9781fd776bbdae197aa287cb and
passed 15 examples and 30 regression and control checks in total.

The median and histogram changes have separate conventions and
callers. With these two drafts the 460 proposals and all 556 pairs
passed again in both orders before and after integration with 46b34fc3.
The source tree was 903d66acf5995d349b510ee0f3063773c159f8c5.
The review app showed 384 pending drafts and 630 member ratings,
including 14 S3-A drafts. The hold on molfile-003 was tested through
the server and the browser.

## December 29 through 465 proposals

The six new corrections were tested on the pin, following release,
parent, isolated branch and combined build. The two ParserUtils fixes
were then combined. Their two example programs and four focused checks
passed together. This reduced the combined set from 466 proposals
with 557 overlapping pairs to 465 with 556 pairs. The same tree
a722e0b89d1191267082c2f0e0adfe307609ef46 resulted. All pairs passed
in both orders on the parent and on 46b34fc3.

The app had 389 pending drafts with 636 member ratings. PLS validation
and flexible alignment moved from S3-A to S2-A on the existing rubric.
Twelve S3-A proposals remained. The reclassification changed no patch,
title or PR body. Browser checks at 1,430 and 390 pixels confirmed the
revised list and the approval hold on molfile-003.

### Explicit hydrogen layout hold

A separate review found an inversion in editorstereo-001 on an input
with a leading H atom before helper preparation. The isolated and
combined revisions change an R assignment to S while the unpatched
parent leaves it unspecified. Keep the draft out of the submission queue
until the ordering error is fixed and checked. At 12:34 UTC the app had
no outstanding approval for it. Temporary-state server checks refused
both approval and publication. A browser click showed the warning and
sent no approval request. The separate molfile-003 hold also passed its
browser check.

## December 29 collection edits

Listener ranges, paste order and coordinate export for the same
collection model were reviewed in one draft with a memory-backed
transfer and local file selection. With the collection patch included,
466 proposals and 556 overlapping pairs integrated without conflicts.
The tree was 2a5a91e94cf245cde2b5422d0521605f9538b26e.
All 637 pending member ratings were displayed at desktop and mobile
widths. Both approval holds rejected publication and warned in the
browser. The editor case remained outside the green combined suite.

## December 29 editor revision and paired sorting

Both sort index changes were pooled because the same signed midpoint
addition occurs in both classes. The upper quartile example used
715,827,883 integers. The parent indexed outside the array. Isolated
and grouped results were both zero. The small QuickSort example shows
the arithmetic, with separate bounded bytecode checks for eleven loops.

Pooling 468 heads into 467 preserved tree
`3d6324ad6e1dc32c35b70ece565e4a0dfe2e0bda`.
Replacing the editor revision produced
`c60f4fa95086cb9fdb6fe1d82265becdf382c351`.
All 467 heads integrated on 46b34fc3. The 556 overlapping pairs
were checked in both orders, directly and against that upstream
base. None conflicted. All 3,040 portable checks passed together.
The administrative hold for molfile-003 remains in force.

The review app reproduced both displayed diffs on all 391 pending
drafts. Of these, 382 used eight-character object names. All 29
altered samples were rejected. No stored review text was rewritten
for the object name change.

## December 29 query and numerical review

The editor hold was lifted after the replacement passed both isolated
and combined checks. The molfile-003 hold remains. The query editor
draft groups atom lists, neighbour counts, oxidation selection and
disabled ring settings. The ring-size matcher can also be used without
the editor. It has separate direct and indexed controls.

All 76 upstream PR heads and base 46b34fc3 were rechecked. The 471
heads integrated with 558 overlapping pairs checked in four directions
and no conflicts. Tree `e409acd1dc63ae90edc98165fdaadccdb1e4a77a`
passed all 3,059 portable checks. The app displayed all 643 pending
ratings at both widths. The two shape drafts cross-reference the pose
dependency. Dense records have a separate compatibility warning.

## December 29 excluded neighbours and fragment matching

Three pairs were pooled. The atom editor needs both its boundary
and excluded-neighbour changes to reject all six excess matches.
The matcher draft addresses ring size and oxidation constraints.
The Flexophore objective draft checks capacity and invalid query
diagnostics. Each body has two numbered Java examples. Both examples
were replayed against the unchanged parent, their individual corrections
and the grouped source.

Before grouping, all 477 heads and 572 overlapping pairs passed.
After grouping, the 474 heads and 565 pairs passed in all four
directions. Both integrations produced
`d8e31453d504496349578784bc507b09406293c9` on 46b34fc3.
All 649 pending member ratings were visible on desktop and mobile.
The server and browser guards for molfile-003 still passed.

## December 29 probability and stationary-point changes

The two probability calculations in Smile share a draft with separate
examples for zero weights and overflow in frequency totals. The
minimizer change has its own gradient checks. All six application
orders of the three numerical patches produced the same source on
each tested base.

The combined integration on 46b34fc3 had 477 proposals and 598
overlapping pairs before pooling and 476 proposals and 586 pairs
afterwards. Both gave `5cfda861d2f282099d9e8e66cd6dcab982910f0b`
without conflicts. All 400 pending drafts reproduced both diff views,
all 29 altered checks were rejected and all 652 individual ratings
were visible at both tested widths. The molfile-003 guard still blocked
the browser request and direct server actions.

## Combined example replay on d8e31453

Alongside the conflict checks, 746 runnable demonstrations across the
474 open and pending proposals were compared in isolation and together.
Each isolated overlay used the proposal's changed classes and resources
on 4a80692d. Both executions used fresh temporary directories. Of 746
pairs, 740 yielded byte-identical stdout, stderr and exit status.
Six differed only in stack trace line numbers, the memory diagnostic,
temporary paths or elapsed time. Four examples intentionally ended
with the same exception on both builds, covering mismatched array rows,
truncated fragments, stereo enumeration overflow and uninitialized
fragment generation. No other differences or timeouts were observed.

This checks the examples supplied with those revisions. It cannot rule
out every semantic interaction or establish compatibility with future
upstream commits.

## Squash and duplicate controls

An ordinary merge records both parents. When the first proposal is
squashed into the upstream branch, the branch tip is absent from the
new ancestry. A later merge can therefore use a different common base.

[The local checker](../scripts/review_merges.py) now also simulates
both aggregate orders with a single-parent commit for each applied
proposal. Require all four results to match. Reject an individual
proposal already present upstream and a redundant proposal that adds
nothing after the preceding changes in either order. Such revisions
can merge cleanly while still creating unnecessary review work.

[Seven tests](../scripts/test_review_merges.py) exercise the histories,
including a squash already on the target and two different commits
carrying the same edit. All 476 heads on 46b34fc3 produced the same
5cfda861 tree in all four runs, with no redundant proposals found.
The checker only writes temporary Git objects and cannot make claims
about arbitrary future revisions or every possible order.

## December 29 Sketch, arrays and regression training

The Sketch round trips, integer membership checks, Smile array shapes,
and regression training and reporting changes are now four drafts.
These cover eleven original examples across eight previous proposals.
The examples were run against the parent and the individual and
grouped changes. Both fixes for the mismatched row example produced
the same exception type and row lengths. All 22 grouped test and
control selections passed.

The 481 proposals with 587 overlapping pairs became 477 with 568
pairs, including the same 76 open revisions. All four integration
orders at 46b34fc3 gave `6a9ca18d9c5e38977687b0fab64ff74a231f85ed`.
The two app widths retained 657 severity and confidence records.
Both diff views passed for all 401 drafts. All 29 altered inputs were
rejected. The browser and server blocked molfile-003 against #280.

## December 29 filter and layout checks

The floating-point sliding filter and vertical layout have separate
callers, contracts and changes. Each was added at S1-A. Layout
alignment and resizing failures stay attached to the same proposal.
Legacy assignment and dense histogram limitations are recorded in
the registry and Flexophore drafts.

At 46b34fc3 all 479 proposals and 568 overlapping pairs passed the
four integration orders and pair checks. The resulting tree was
`4712f5327e3fc1d70edc343272fe0a7112de4433`. Both diff views matched
for all 403 drafts. All 29 negative cases were rejected. Both widths
retained 659 member ratings and the molfile-003 hold remained active.

## December 29 pooled interactions and empty views

For tree `4712f5327e3fc1d70edc343272fe0a7112de4433` the 479 proposals
supplied 756 runnable examples. Separate builds and the combined JAR
gave 749 identical results. Seven differed only in diagnostics such as
line numbers, temporary paths, elapsed time and memory. Four intentional
exception demonstrations were included.

The empty view revision 4c94a570 adds a popup guard under chemistryview-002.
The isolated change passed seven checks and the pooled and integrated
changes passed ten each, both with and without Java assertions.
All 479 proposals and 568 overlapping pairs passed the integration checks
at 46b34fc3, yielding tree `961e92c0bf91e1f30a7b467daf4e3ba18fb5eb45`.
Both views of all 403 pending diffs matched. All 29 altered cases
were rejected, and 659 member labels were visible at both widths.

The local app also blocks molecule3d-group-001 while a match on a
reordered target is being investigated. The browser and server rejected
both this group and molfile-003. No approval was recorded.

## December 29 selection and fragment output

The bond selection draft includes both graph-copy changes and the
existing query transfer correction. A mask extension alone exposed
24 configuration errors among 80 inputs. The second group covers
enumeration and coordinate preservation in Fragmenter3D. Six examples
and their paired tests were repeated on the grouped changes.

Before pooling, 481 proposals with 570 overlapping pairs passed.
After pooling 478 proposals with 568 overlapping pairs produced the
same tree `6a5b4fee860e78e1637e5eafa3d94dce1117f527` in both ordinary
and both squash orders. The 402 pending proposals retain 661 ratings.
The registry and header error review and the tautomer index migration
warning are attached to the relevant pending drafts. Keep markush-003
blocked until unrestricted alternatives have been checked on a revised
proposal. The browser and server rejected the held revision.

## December 29 movable search

The S3-B structureselection-group-001 replaces molecule3d-group-001
and incorporates the search correction. All 24 orders of the four
changes produced the same source. Both the isolated group and combined
build passed all 11 local tests and 576 mapped searches. The 478 heads
and 576 overlapping pairs produced tree
`d1f6d3f9665838964205c7394e8ad6ae24cf0cc5` in four integration orders.
The 402 pending proposals cover 662 findings. All diffs were checked
and 29 altered requests were rejected. The superseded revision is
blocked, as are the original mutation swap and mixed Markush drafts
while their replacements are tested. Keep molfile-003 on hold for #280.

## December 29 selected products, fragment destinations and worker limits

| Draft | Rating | Evidence and approval condition |
| --- | --- | --- |
| markush-group-003 | S3-C | Explicit restrictions survive selection while ordinary siblings retain their hydrogen count. Enumeration semantics need review. |
| molfile-006 | S3-B | V2000 property loss and V3000 zero element share a list conversion boundary. Singleton input convention is uncertain. |
| mutator-group-002 | S2-B | A swap alone gave stereo warnings on 48 products. All 732 passed with cleanup. |
| subflex-group-002 | S2-B | 48 merge orders agreed. All 18 reused mappings were repaired. |
| search-group-008 | S2-D | Status is S2-B after the listener failure. The progress range remains D. Wait for rxsearch-group-004 and rxsearch-003. |

The worker group was checked with both matching patches in each
order. The status listener returned both hits in all four runs.
The app rejected approval and publication before the prerequisites
were met. Across 25 pairs of simulated records, only two confirmed
merges satisfied the condition. Substituting a different job revision
kept approval blocked. The original molfile-003 hold for #280 remains.

The 474 heads, including 76 open proposals, produced
`c756dac0848f9ecb49c48a2e9898b001ffbd9a16`
in four integration orders. All 562 overlapping pairs merged in the
tested directions. The 398 unapproved proposals cover 663 individual
findings. All 398 diffs loaded and 29 invalid requests were rejected.
These checks apply to the captured revisions on 46b34fc3. They cannot
exclude a semantic interaction outside the exercised cases.

The tested Markush and mutation revisions passed the full corrected
comparison before their holds were removed. Earlier revisions stay
blocked. The negative comparison initially lacked six entries because
the candidate unit test was run before recording the new observations.
After recording those entries, all nine comparison tests passed.
The Smile variance and correlation proposals are temporarily blocked
pending checks on translated data. A short patch can target a different
overload when applied out of order. The Git merges used here gave the
intended files.

## December 29 arithmetic range and covariance

The S2-A smilecov-group-001 combines ten changes. A variance-only
correction can leave a self-correlation of three. Correcting the
arithmetic together preserved the 15,625 ordinary pairs. Rescaling
is a separate decision. Applying it before the comparison can hide
a defect. Keep the controls in the original units.

The 475 heads with the additional covariance change gave 573 overlapping
pairs. Pooling reduced this to 472 heads and 543 overlapping pairs, with
the same integrated source tree
`668a0d9753480b9a718566d9572a338e07a487b0` in four orders. The 396
pending proposals cover 664 findings. The app loaded all 396 diffs
and rejected 29 negative controls. Keep the older variance and
correlation revisions blocked.

## December 29 flexophore, interaction and entry records

| Current draft | Grade | Included changes |
| --- | --- | --- |
| hidden-group-006 | S2-D | Existing view and hidden-point drafts plus the S2-B destination reuse case |
| interaction-group-008 | S2-B | Oxygen assignment through implicit and explicit hydrogen paths |
| mmcif-group-004 | S2-B | Item dispatch, spelling, multiline text and optional metadata |
| pdb-group-017 | S2-B | Missing fields, reference and caveat records, dates and transformations |

All 19 paired examples passed on the four groups, including the
expected before and after behavior. The visibility, assignment and
metadata probes were repeated against those groups and the combined
source. A change in classification for methyl hydrogen carbonate and
the handling of explicit question marks or dots in numeric fields
remain outside these corrections.

The 473 proposals before pooling and 467 after gave 549 and 540
overlapping pairs respectively. Both sets produced
`01364b0194b4c26d50fc0de21bab2c3e9cdf5855` in the four merge orders.
The app checked 391 diffs and rejected 29 negative controls.
Both older SMARTS drafts are held during review of recursive
hydrogen restrictions.

## December 29 search and coordinate fields

| Draft | Grade | Review boundary |
| --- | --- | --- |
| smiles-group-013 | S2-B | Five changes, held for exact hydrogen counts in disconnected queries |
| mol2-group-002 | S2-B | Six changes across reading, writing and selecting records |
| bitsettree-group-003 | S2-C | Five changes with the distinct row supplement. Serialization remains independent |

The first two pools retained tree
`e13b0b8cb21a77c45b700d1c983e0c806df836f9` across 468 then
464 heads, with 546 then 532 overlapping pairs. The search supplement
changed the combined source. Its 463 heads and 530 overlapping pairs
agreed across all four orders on
`84514cffedd3d7fd18186a04fd2ff7d9a40c9d22`. The 76 open PR heads
were unchanged. All 16 original examples passed their paired checks.
The distinct-row and wide-coordinate examples were run separately.

The app checked 387 diffs and rejected 29 negative controls. Only
the tested row and coordinate groups can bypass their earlier holds.
The SMARTS, reaction search and molfile-003 holds remain in force.
Clean merges give no guarantee for untested inputs.

## December 29 ordering and selection

| Draft | Grade | Scope |
| --- | --- | --- |
| structurecalc-group-011 | S3-B | Nine selection and extraction changes, requires #292 |
| intvec-group-007 | S2-B | Eight input, copy, hash and arithmetic changes |
| intvec-group-015 | S2-B | Eight packed write and comparison changes |
| force-group-009 | S2-B | MMFF coordinates and stationary starts |
| docking-018 | S2-B | Coordinate ownership on direct pose construction |
| treewalk-group-002 | S2-D | Reuse and disjoint results with two boundary policies |
| extfunc-group-004 | S2-B | Seven group and ring predicates |
| matrix-group-006 | S2-C | Five shape and comparison checks |
| matrix-group-008 | S2-C | Seven selection and conversion changes |

The first four pools retained tree
`84514cffedd3d7fd18186a04fd2ff7d9a40c9d22` at 456 heads with
494 overlapping pairs. The pose correction gave 457 heads with
495 pairs. Consolidating the walker and then the functional group
and matrix changes gave 456 and 451 heads, with 494 and 479 pairs.
All three latter runs agreed on
`78811c5e26088025697484b810a7bac2e4526fff` in all four orders.
The 76 open heads and upstream 46b34fc3 were rechecked. All 50
constituent examples were repeated on their respective pools.
The new pose example was checked on the unchanged and corrected JARs.

The app checked all 375 diffs and rejected 29 negative controls.
The selection hold requires the tested group revision, a submission
record for structurecalc-010 pointing to PR 292 at a82ac634 and
a merged receipt with its URL and merge SHA. Pending or malformed
records, changed requirements and premature publication were challenged
in temporary state. No live approval was used for the tests.

Without the prerequisite, all 2,640 triple-bond cases still lost
the correct order in plural extraction. With it and the nine changes
all 5,280 extraction sequences passed. Formatting remains independently
reviewable. The matrix comparison and selection changes alone left
30 separator and 36 tagged-output failures. The formatting draft
corrected them on both the merged subset and the complete tree.

## December 29 assembly and classification

| Draft | Rating | Scope |
| --- | --- | --- |
| ring-005 | S1-A | Skip the immediate return on the starting bond |
| dbreaction-group-001 | S3-B | Registration, capacity and failed remaps |
| pdb-group-006 | S3-B | Metal contacts, solvent assignment and water geometry |
| flexmatch-group-007 | S2-B | Descriptor creation and atom mapping |
| flexmatch-group-009 | S2-D | Matching at the point limit, cache state and zero lengths |

The final group inherits D from the invalid-query diagnostic. The
assignment equality change remains separate. No loss of a search
result was shown. The registry problem is S3-A individually. The
additional retry case is S2-B because failure is already signalled.

The same four orders gave tree
`fcc2451b293946f2c62c3d317d43c3a140714017` for 446 heads and
472 overlapping pairs against 46b34fc3. The 17 original examples
and their paired controls were repeated on the four pools. Four
combined examples were checked on the pin, release, parent, pooled
build and complete tree. The latter passed 1,536 assembly checks,
478 matcher checks and 1,512 classifier checks. All 370 pending
diffs passed and 29 negative controls were rejected. Approval of
the superseded classifier revision remains blocked. No review
approval was inferred from these results.

## December 29 stereo group ranking

The three changes in canonical-group-010 were checked against 4a80692d,
the pinned version and 2026.12.2. On the original six-centre example,
reversing the middle AND pair changed the key. The two keys agreed after
deferring normalization alone. Their common value changed again after
the other ranking corrections. The example displays the equality test.
The separate configurations, observations and orbit checks are described
in [relative parity order](relative-parity-order.md).

The standalone OR change exposed a numeric split in two-group chains.
The alternate partial correction left 2,000 OR re-encoding changes.
The two-edit combination still gave incorrect counts in 14 three-group
series. The application blocked the standalone and intermediate revisions
before the final combined revision was enabled. That revision alone passed
all three panels and matched the complete candidate on them.

All four merge orders gave tree
`f7e808f695bc98b539a95f9f2453a83442622945` for 447 heads.
The 483 overlapping pairs passed all four checks. All 371 pending diffs
were verified and 29 negative controls rejected. The publication guards
retain their earlier holds including molfile-003 against PR 280.

## December 29 layout and order

| Draft | Grade | Interaction evidence |
| --- | --- | --- |
| editorstereo-group-001 | S3-B | [216 sequences](review-editor.md) including immediate clear and undo, 72 failures per assertion mode on the earlier combination and zero after correction |
| force-group-007 | S2-D | [Water preparation and numbering](mmff-order-paths.md) agree across 1,728 cases. The separate docking change takes chlorine slopes from 7/18 to 18/18 and reports from 4/12 to 12/12 |
| hidden-group-007 | S2-D | [Visible copies](visible-mode.md) retain the carbonyl acceptor even with the nitrogen omitted |
| vizhelper-group-004 | S2-B | Mandatory labels follow the selected point through reordering |

The four drafts replace related singles and earlier combinations. The
lowest confidence of each group is retained. Across 367 drafts and 76
open heads the four integration orders gave tree
`aa9204f6254d5de9a7f396c6b9b818e3a6004ccd`. All 474 overlapping
pairs also merged in the tested orders. All draft diffs passed validation,
including rejection of 29 invalid controls. These checks apply to these
revisions only. Existing approval restrictions still apply.

## December 29 mirror partners

The local proposal 8338529e combines canonical-008 to canonical-010
and chirality-005 (S3-A). The four aggregate merge orders for 366
drafts and 76 open heads yielded tree
`c7951815ca1f184119ea5c00679cc23c7040ce65` on 46b34fc3. The 474
overlapping pairs merged in the four tested orders. The combined
tree passed all 3,213 portable checks. The app verified every pending
diff and rejected 29 damaged controls. Both server and browser blocked
the held draft. The [four-leaf panel](relative-mirrors.md) passed but
a separate 648-case eight-leaf review identified 14 new round-trip
failures against the previous combined tree. Total round-trip failures
fell from 32 to 27. Keep this revision held.

## December 29 revised stereo tie handling

Revision b91ead6a supersedes 8338529e. The 442 heads and 474 overlapping
pairs passed the four aggregate and four pair checks on 46b34fc3.
The combined tree d84ca23b reproduced the portable outcomes. All 366
diffs passed validation, 29 negative controls were rejected and the
older proposal remains blocked. No approval was issued. See the
[remaining differences](relative-mirrors.md#eight-leaf-challenge-and-revised-ranking)
for the isolated and combined results.

### December 31 MMP JSON

The pending mmp-group-008 was expanded as mmp-group-015. The old link
is retained. All three examples produced their expected changes, and
the existing name and locale tests passed alongside the image checks.
All 445 proposals integrated at 46b34fc3 in both orders with and without
squashing. The 487 overlapping pairs had no conflicts. The resulting
tree 1e7d10c7 matched the earlier combination plus the image edit.

### December 31 classifier result fields

| Proposal | Members | Shared scope |
| --- | --- | --- |
| reaction-group-017 | reaction-017, reaction-018, reaction-019 | Index bits, highlighted bonds and half-reaction names |

The [classifier panel](classifier-output.md) confirms the three effects
separately. The earlier proposals cover logging, rejection and mapping
changes. At 46b34fc3 the 447 heads merged cleanly in both orders and
both squashed orders. The integrated tree 18becf9a matched the combined
build. The app retained 371 pending proposals covering 681 pending
entries and ten proposals in the S3-A filter. Both tested widths passed.

## December 31 · residue templates and overflow

The pdb-020 proposal has rating S3-A. Opposite configurations
collapse on a single residue. The app links the [assembly regression](pdb-residue-stereo.md)
in both directions. The residue correction must land before #327.
The existing submitted revision remains unchanged. No approved draft
was edited. The desktop and narrow list checks found 682 pending
entries in 372 proposals including 11 S3-A proposals.

The 76 open heads and 372 pending proposals based on 46b34fc3 had
492 overlapping pairs. Both merge orders and both squash orders
succeeded, with combined tree 45124585780e60780666d3baf247e251163e3cb9.
A clean merge alone missed the protein regression in the prior tree.
