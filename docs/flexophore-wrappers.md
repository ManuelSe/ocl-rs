# Flexophore creation, matching and subgraph preparation

## Public entry points

`FlexophoreWrapperTest` checks each `FlexophoreCreateFunctions.create`
overload, including null coordinates and an `IDCodeCoord` containing 2D
coordinates. Aminoethanol has one terminal nitrogen and one terminal
oxygen. Each point must refer to the appropriate element in the decoded
graph and carry its atomic number in the low seven bits. The graph order
used for checks is the IDCode order for decoded molecules and the input
order for direct construction. The direct descriptor call strips a small
disconnected sodium ion in place. A copy is needed to retain both components.

The N–O histogram must be symmetric, nonempty and confined to the first
12 half-ångström bins. The sum of three ordinary single-bond lengths
bounds the end-to-end distance well below 6 Å. The checks deliberately
leave individual sampled probabilities and absolute coordinates free.
Supplied conformations with exact distance oracles are covered in
[flexophore creation](flexophore-creation.md).

For para-aminophenol, two single-atom end groups and the six-membered
ring with both attached end atoms give three distinct point memberships.
Separate creation through `MatchFlexophoreNodesMain.create` and
`IDescriptorHandlerFlexophore.createVisualDescriptor` is followed by a
visual self-match. The result must preserve every membership, bijectively,
with unit similarity. The non-main `pairMatch` example converts both
inputs to compact descriptors. Three matching rows and the overall
score are checked through the displayed values. The demonstration
`main` and utility constructors are excluded. The class is isolated
during JUnit execution and restores the output stream even on failure.
No shared generator settings are changed.

Other controls cover the default objective thresholds, union of distinct
interaction types with retained frequencies, independent visual copies,
interface-based node similarity, indexed edge order and the colour list
boundary. The 16-entry palette is shared. Larger lists use an even hue
divisor, so 17 colours agree with the first 17 of 18. The tests read the
shared palette without editing it.

## subgraph-005

`SubgraphPreparationTest` distinguishes fresh and prepared molecules.
For pentane, one bond of expansion from either terminal carbon gives
groups {0,1} and {3,4}. Each group is mandatory. Atom 2 is the ungrouped
centre with ordinary weight. The general extractor, the creator's carbon
filter and the public weight helper are checked on separate graphs.

| Graph | Pin 8b796f0e | Proposed correction |
| --- | --- | --- |
| Fresh pentane copy | No groups, all weights 1 | Two groups, weights 2 2 1 2 2 |
| Prepared butane extended by C | Only the first pair | Both pairs |
| Fresh benzene or cyclohexane | Null neighbour array during weight calculation | One mandatory group |
| Prepared pentane and rings | Expected groups and weights | Unchanged |
| Fresh aminoethanol | 2 1 1 2 | Unchanged |

`SubGraphExtractor.extract` reads the input atom count before preparing
neighbours. This violates the precondition of `ExtendedMolecule.getAtoms`.
Preparing rings on a copy leaves the earlier loop bound unchanged. The
creator also consults the original neighbours when filtering isolated
carbons. Calling `ensureHelperArrays(cHelperNeighbours)` on the original
at entry corrects both paths. The weight helper accepts a `Molecule3D`
without a documented preparation requirement. Normal conformer generation
already prepares its molecule. No impact is inferred for that prepared path.

Ordinary explicit H atoms may be moved to the end during preparation.
A labelled pentane with a leading H checks group identity by atom name,
the retained hydrogen partial charge and the alignment between weights
and the new atom order. The direct general extractor may now reorder
such an input where previously its copy alone was prepared.

## Reproduction

JUnit Platform Console with Java assertions enabled ran the 11 tracked
tests twice on 8b796f0e and once each on release fca222ea, PR parent
4a80692d and the combined baseline on b0660c44. All passed. The tracked
`PIN` observations are distinct from the proposed regression expectations.
On the pristine PR parent four of the five corrected preparation tests
failed and the prepared control passed. The one-line change compiled
with `javac --release 8` and passed all five on each baseline. The PR
example was compiled separately and run before and after on all four.

The separate aromatic fraction correction subgraph-004 changes the
aliphatic extractor. Both patches applied with zero fuzz. The combined
builds passed the five preparation tests, six wrapper tests and three
aromatic controls on each baseline. The pooled pin passed another 137
existing cases selected with
`(Flex.*|PointNode.*|NodeSimilarity.*|Subgraph.*|SubFlex.*|DistanceBins.*|DistHist.*|MolDistHist.*)Test`.
The proposal awaits review.
