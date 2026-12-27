# ExtendedMoleculeFunctions structural counts

`ExtendedGroupFunctionsTest` supplements the [graph and selection
checks](extended-graph-functions.md). The fixtures carry atom maps assigned
before three seeded atom and bond shuffles. Ring and CIP helper levels are
alternated. Both atom-level membership and whole-molecule totals are checked
where a predicate is exposed. Predicate names alone do not define all
chemistry conventions. The proposed boundaries are recorded below.

## Provisional findings and decisions

- **extfunc-005, terminalCarbon.** Both cyano and isocyano are explicitly
  named in the methods' comments. Nitrogen gas contains no carbon, while
  methyl isocyanide has a terminal carbon triple-bonded to nitrogen.
  The reference reports two and zero respectively. Use a C≡N bond with
  terminal nitrogen, or the two-neighbor nitrogen and terminal carbon
  pattern from `MoleculeStandardizer.unifyIsoCyano`. Check both the neutral
  drawing and the standardized charge pair. A nitrilium ion with substituents
  at both ends is excluded. Existing terminal cyanide behavior is retained.
- **extfunc-006, oxygenPair.** Even formic acid is missed. The loop checking
  `etherO` and `carboxyO` tests carbon neighbors and rejects every ordinary
  carbonyl carbon. Change the atom and pi checks while retaining the original
  single and double bond conditions. This interprets the predicate as the
  local C(=O)–O motif, including acids, carboxylates, esters, lactones and
  anhydrides. Carbonates and carbamates also contain that motif. Their
  inclusion is an explicit interpretation for review. The separate
  `AtomFunctionAnalyzer.isAcidicOxygen` handles acid and charge policies.
  Aldehydes, amides, ketones and carbon dioxide lack the oxygen pair.
- **extfunc-007, carbonylOxygen.** The oxygen of acetone or acetaldehyde
  can satisfy a single-neighbor test. The proposed change requires a
  single C–O bond. For a hydroxy ketone only the hydroxyl remains. The
  existing single-bond heuristic includes phenols, enols and alkoxides but
  misses an O–D alcohol and a geminal diol in these fixtures. These are
  characterization controls. No general hydroxyl reclassification is proposed.
- **extfunc-008, isopropylSites.** The method repeats the entire
  heteroaromatic counter and reports one isopropyl group on pyridine. Use
  one site for each CH attached to three nonhydrogen neighbors including
  at least two methyl groups. This convention counts isobutane once and
  diisopropyl ether twice. D and T substitute for hydrogen. A quaternary
  center, isopropenyl carbon and unbranched propyl chain are excluded.
- **extfunc-009, ringAromaticity.** The current test includes all six
  benzene carbons. The proposed atom-level interpretation counts only
  nonaromatic ring atoms of the requested element. It includes all six
  carbons in cyclohexene and four in tetralin. The two shared aromatic
  carbons in tetralin are excluded.

No production callers of these five counters were found elsewhere in
upstream Java. Only the cyano methods explicitly document the grouping.
All findings remain subject to independent review. Other tests characterize
sulfur, net and local charges, R-group labels, wildcards and aromatic ether
oxygen without changing their semantics.

## Verification

Offline Maven `-Dtest=ExtendedGroupFunctionsTest,ExtendedGraphFunctionsTest
test` passed 20/20. Console runs reproduced all twelve new tests on pin
8b796f0e twice, 2026.12.2 and 4a80692d. The isolated `PIN = false` copy
fails five tests on every parent. Each single patch changes only its
associated test on pin and snapshot. The five together pass 12/12 and
all nine ExtendedMoleculeFunctions patches together pass 20/20 corrected
tests. Reverse patch application reproduced the combined sources. Each Java
8 example was run on all three parents, isolated pin and snapshot builds,
and the combined snapshot.

A separate graph sweep enumerated connected simple carbon graphs of degree
at most four on one to six atoms with single bonds. The oracle counts
degree-three vertices with at least two degree-one neighbors. Implicit H,
explicit H and explicit D gave 66,471 starts per build, including 2,082
with at least one such site. The combined corrections on pin and snapshot
agreed throughout. This checks topology and isotope handling only. Physical
stability of the graphs is outside these tests. Accepted outputs are unchanged.
