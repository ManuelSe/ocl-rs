# Pharmacophore tree descriptors and node reconstruction

TreeDescriptorTest exercises the PTree handler, nodes, generated trees, cuts
and direct versus recursive matching. All molecules are synthetic. The
assignment solver and ionizable-group patterns have separate coverage in
[assignment-panel.md](assignment-panel.md) and
[ionization-panel.md](ionization-panel.md).

## Independent expectations

- For 6,561 feature-vector pairs in both directions, expand each polar entry
  into three copies and each aromatic or lipophilic entry into one. Twice the
  multiset intersection divided by total cardinality gives the weighted Dice
  score. Two empty feature vectors contribute zero. The node tests combine
  70% chemical overlap with 15% each for effective atom count and weighted
  volume overlap. They check both similarity overloads, the inclusive size
  ratio of two, zero nodes, paired link nodes and a ratio just outside the
  cutoff. This tests the model's stated semantics, without assigning real
  binding affinities to the scores.
- In ethanol the oxygen supplies a donor and an acceptor. Benzene and
  cyclohexane share six lipophilic entries. Only benzene has six aromatic
  entries, so their chemical overlap is 2/3. Naphthalene has two shared
  atoms with weight 1/2 in each six-membered node. The sum of node sizes
  is ten. Atom sets, sizes, edges and linkage survive reconstruction.
- A manually packed big-endian Base64 record checks the five legacy fields.
  The codec panel covers string and byte input, missing or malformed data,
  weights, link roles, setters and recalculation, removal of a leaf, source
  molecule preservation, and the 40/41-node boundary.
- Every cut of a weighted star is checked in both directions. Each endpoint
  belongs to one side and each head is counted once. A bounded list catches
  a repeated path before the faulty recursive traversal exhausts the stack.

## Geometry and versioning

For two intersecting spheres of radii r and R at separation d, the common
plane is x = d/2 + (r − R)(r + R)/(2d) from the first center. The retained
volume is the integral of π(r² − z²) from −r through x. This gives an
independent reference for the implementation's cap subtraction. The tests
use the upstream radius table as model input and check the fixed bond-length
inputs for ethane, both atom orders of methanol, methylamine and formaldehyde.
Isolated carbon, nitrogen and oxygen are full spheres. This pairwise model
does not account for multiple intersecting caps at a shared atom.

The supplemental geometric check formed all 121 ordered single-bond pairs
from B, C, N, O, F, Si, P, S, Cl, Br and I. A bisection located the equal
cross sections and Simpson integration evaluated each retained volume.
All 242 values differed on the unchanged builds. The isolated cap correction
and all candidates together agreed within 1e-10 on each build. These are
model geometries without any stability assumption for the input pairs.

**Proposed migration for ptree-001.** Keep existing 1.0 stores separate.
Build 1.1 trees from the original molecules and regenerate synthon trees
using the original generic products. Re-encoding old nodes would preserve
the old volumes. Rebuild similarity indexes and cached scores, check
reference pairs and score cutoffs, then switch query and database versions
together. Keep the 1.0 inputs and reader for rollback. Encoded strings carry
no version, so the version needs to be tracked with the store. PharmGraph
uses temporary nodes but its output encodes graph, ring and feature fields
without the volumes. No separate PharmGraph version change is proposed.

## Isolated review items

| ID | Pinned observation | Proposed correction |
| --- | --- | --- |
| ptree-001 | Cap factor added, plane measured from the opposite center | Use the correct cap product and orientation, bump PTree to 1.1 |
| ptree-002 | Ethane self-comparison selects edge −1 | Skip unused split rows |
| ptree-003 | Repeated ethanol matches grow from size 3 to 5 to 7 | Combine cached halves into a new result |
| ptree-004 | A size-three tree can split into parts totaling four | Deduplicate the head in the index set |
| ptree-005 | Traversal follows an edge back indefinitely | Track traversed edges locally and pass each parent path to its children |
| ptree-006 | Editing ethanol to propane leaves polar flags on carbon | Clear retained feature sets on each calculation |
| ptree-007 | Re-encoding the failure marker throws | Preserve failure markers and handle missing inputs consistently |
| ptree-008 | Empty input starts traversal at atom zero | Skip traversal and produce an empty failed descriptor |
| ptree-009 | Explicit ring and aromatic flags disappear | Append an optional mask only when either flag is set |
| ptree-010 | The volume getter returns weights | Return the stored volumes |
| ptree-011 | A finite zero score cannot beat the initial zero | Allow the first valid zero match to be retained |

For ptree-009, original records decode with both flags unset. Old readers
ignore the optional suffix, so a subsequent save with an older writer loses
it. Ring metadata cannot be recovered from historical unset flags. This
change does not infer aromaticity or alter the generator's feature rules.

## Survey and interactions

The supplementary comparison used the following SMILES in order.

```text
CC CO CCO CCN CCCO CC(C)O NC(C)O CC(C)(C)C CCCCCC CC(=O)O CCNCC
c1ccccc1 C1CCCCC1 c1ccccc1O C1CC2(CC1)CCC2 c1ccc2ccccc2c1
C=O CN CCC CCl C#N C#CC N#N C O COC
c1ccccc1-c1ccccc1 c1ccccc1-c1ccccc1-c1ccccc1
```

The volume correction changed 26 of 28 encoded trees. All 28 PharmGraph
IDCodes were identical. The 24 multi-node trees give 576 ordered matcher
calls. Unchanged builds threw for 253 pairs and returned NaN for ten.
The split guard alone exposed 76 additional zero-score cases among those
253. Review ptree-011 with ptree-002. The separate cache correction changed
eight first-call scores because cached branches can also be reused within
one search. The volume correction alone changed 298 scores. With all
candidates applied, every pair had a finite score in [0, 1], both reported
sizes matched the inputs and a second call agreed exactly. These invariants
do not establish optimal match assignments. Failed trees must still be
screened before scoring. Arbitrary malformed graphs and very deep recursion
are outside this panel.

## Verification

Select TreeDescriptorTest with the JUnit console. All 25 pinned tests
passed on 8b796f0e9e24, fca222ead6ce and 4a80692d978b. Each isolated patch
changed only its challenge, and all corrected expectations passed together.
The 11 examples were executed on the original, isolated and combined builds
(99 runs). Old and new flag readers were checked in both directions.
Focused JaCoCo 0.8.13 measured 13/13 methods and 54/54 lines in
DescriptorHandlerPTree, 35/35 and 178/178 in PharmacophoreNode, 14/14
and 160/180 in PharmacophoreTreeGenerator. Recursive matching and extension
cuts remain partial. Worktree integration with `python3 scripts/project.py verify`
passed 973 tests with 119 previously registered corrected differences before
registration of these candidates. Rust remains blocked.
