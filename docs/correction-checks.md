# Checking proposed corrections

Run `python3 scripts/project.py verify` after setup. The first run uses
the unchanged [Java characterizations](../validation/java/src/test/java).
A second JVM checks what happens when the proposed outcomes are required.
Every named regression in the [register](../validation/deviations/open.json)
must disagree with the pin in the recorded way. Every linked control must
still pass. An unexpected success requires investigation just as an
unexpected failure does.

## What is compared

The [patch](../validation/deviations/expectations.patch) changes test
expectations in a temporary directory. Only those test files are recompiled.
Their classes come first on the comparison classpath. The project uses
the JUnit Platform launcher for the same JUnit release as Surefire.
This test dependency does not change the OpenChemLib build.

[Challenge.java](../validation/deviations/Challenge.java) runs every
inventoried test method. It checks actual completion by class and method,
including failures in containers, duplicates, omissions, aborted cases and
skips. It records the exception type and the first frame in the test class
for failures. [Observed sites](../validation/deviations/observations.json)
are provisional, pinned to the line numbers **after** the patch. After a
source edit inspect the failing predicate before updating any line number.
A site match alone cannot show that an expectation is scientifically correct.
An independent reviewer still needs to inspect both the assertion and its
basis. None of these sites authorizes a scientific exception.

269 additional methods exercise consequences of the same findings.

| Method | Reason |
|---|---|
| CdxExportTest.stereoNodeFields | A doublet on stereogenic phosphorus needs the CDX radical value 2 |
| MesoAnchorTest.anchoredGroups | Equivalent relative configurations with absolute anchors must retain their identities |
| MmffPlaneAtlasTest.fusedCarbon | Molecular assignment of the static inversion coefficient on fused carbon |
| MetalCoordinationTest.tiltedRamp | The tilted metal contact follows the analytic ramp |
| MetalCoordinationTest.equatorialFirst | Oxygen reordering retains the same vacancy |
| MetalCoordinationTest.equatorialPlane | Equatorial sites are eligible as the first occupied position |
| DockingStrainTest.reportOrder | The reported strain follows the current butane torsion before scoring |
| ConformerIndexTest.separatedTorsions | Preserve the separated propanamide torsions |
| ConformerIndexTest.atomAndBondOrder | Torsion selection survives atom and bond permutations |
| ConformerIndexTest.largestFragment | Removed fragments cannot supply torsion indices |
| SummaryStatisticsTest.tinyValues | Keep summaries of small observations and count all zeros |
| SummaryStatisticsTest.appendAfterSummary | Append after a statistics pass trims the backing array |
| ExtendedSelectionTest.alkeneSalts | Preserve alkene geometry when keeping a salt component |
| ExtendedSelectionTest.multipleExcludedMatches | Keep unmatched exclusion sites out of all match results |
| ExtendedSelectionTest.excludedColors | Color only matched target atoms |
| WMFExportTest.fontNameBytes | Pack non-ASCII font names without high byte corruption |
| WMFExportTest.closedPath | Emit the closing edge of a path |
| WMFExportTest.curvesAndContours | Preserve disjoint contours and flattened curves |
| WMFExportTest.queryBridge | Draw the dashed query bridge in the exported depiction |
| WMFExportTest.horizontalMirror | Reflect landscape images without crossing rows |
| WMFExportTest.verticalCrops | Choose the same source rows with and without background color |
| InversionRingTest.v2000ChiralFlag | Use absolute groups for meso rings when reading V2000 racemate flags |
| MutatorTest.swapStereo | Preserve stereo across swapped attachments |
| MutatorTest.pyrrolidine | Place nitrogen correctly in a five-membered ring |
| MutatorTest.heterocycleOrder | Check the order of heterocycle positions |
| MutatorTest.groupBias | Apply bias to group deletion |
| MutatorTest.oxygenBias | Check deletion bias for oxygen |
| MutatorTest.fiveAtomClosure | Check five-atom closure probabilities |
| MutatorTest.substitutedRingWeights | Check substituted ring frequencies |
| MutatorTest.oxygenIndices | Use the corresponding oxygen indices |
| MutatorStereoTest.alkeneConfiguration | Refresh diagnostics after an alkene edit |
| MmffCsvTest.allPackagedTables | Require the corrected MMFF94s carbon coefficient in the packaged CSV |
| MmffPanelTest.torsionAndOutOfPlaneVariants | Require the corrected carbon coefficient for both static variants |
| MatrixFunctionsTest.integerForms | Check the sign of integer determinants before accepting factors |
| MatrixFunctionsTest.signedRows | Check the maximizing row and score for signed descriptors |
| MainGroupStereoTest.hydrideDecoding | Check configuration after making hydrogen implicit in an IDCode |
| MainGroupStereoTest.mappedBoronGeometry | Check parity in mapped 3D borate records |
| MainGroupStereoTest.chargeAndQueryState | Check charge and query changes |
| MainGroupStereoTest.isotopeAndAlkylTransfer | Check ligand replacement at boron |
| MainGroupStereoTest.unspecifiedHydride | Check unknown configuration on an unspecified borate |
| MainGroupStereoTest.boratePrioritySweep | Check permutations and atomic priorities at boron |
| DativeStereoTest.productBranches | Separate product arrow tokens from reaction separators |
| DativeStereoTest.allPhosphorusOrders | Check metal placement in every phosphine order |
| DativeStereoTest.chelates | Preserve chelate closures |
| DativeStereoTest.retainedHydrogen | Check metal bonds with retained hydrogen |
| DativeStereoTest.donorGeometry | Preserve geometry on coordinated donors |
| AromaticSmilesTest.alternativeAssignments | Equivalent Kekulé assignments must produce a single aromatic spelling. |
| AromaticSmilesTest.reindexing | Atom relabeling must preserve the aromatic string. |
| AromaticSmilesTest.sixRing | The 13 six-membered ring classes must give 13 distinct strings. |
| AromaticSmilesTest.fusedRings | The 76 fused-ring classes must give 76 distinct strings. |
| SmilesAuditTest.aromaticAndSalt | Naphthalene must retain its spelling after reading a Kekulé traversal. |
| DiastereotopicAtomTest.sourceBonds | Each marked H must give a wedge on the corresponding source bond. |
| DiastereotopicAtomTest.freshOrder | Equivalent explicit hydrogens must retain equal IDs under atom and bond swaps. |
| DiastereotopicAtomTest.expandedCounts | Converting every implicit hydrogen to an explicit atom must preserve the total. |
| HoseCodeTest.deletion | After deletion the HOSE row count must reflect the remaining atoms. |
| HoseCodeTest.freshAndGrowing | New and extended drawings need the same row count as prepared drawings. |
| HoseCodeTest.oneExpandedEnd | Expanding ordinary hydrogen at one end must preserve the cut. |
| HoseCodeTest.expandedComparison | Implicit and explicit hydrogen must agree on the heavy-atom rows. |
| AcceptorGradientTest.cartesianDifferences | The analytical carbonyl derivative must agree with two central-difference step sizes after rigid transformations. |
| NativeRefinementTest.lowerFourthConformer | A lower minimum at the final requested conformer must be included even after earlier finite returns. |
| MCSReactionMappingTest.explicitHydrogen | Explicit product hydrogens survive mapping across atom permutations. |
| MCSReactionMappingTest.rejectedProduct | An unsuccessful match leaves no temporary element markers or query flags on the input. |
| MCSReactionMappingTest.queryState | Preserve atom lists and atom and bond query features. |
| MCSReactionMappingTest.repeatedPair | Legacy isotope markers must not cause repeated assignment of an already matched pair. |
| MCSReactionMappingTest.valence | Mapping must preserve explicit abnormal valence at both ends. |
| MCSReactionMappingTest.remapReordered | Remapping a reordered molecule must produce valid unique pairs. |
| MCSReactionMappingTest.chainRemapping | Remapping must preserve pair uniqueness over all tested chain transpositions. |
| MCSReactionMappingTest.clearVersusRetain | Clear stale automatic numbers on successful assignment and preserve them after no match. |
| MCSReactionMappingTest.retainedManualNumbers | Fresh assignments must skip retained manual numbers. |
| InteractionIsotopesTest.protonatedEsters | Making the existing proton explicit must preserve both ester assignments. |
| InteractionIsotopesTest.substitutionPanel | Individual hydrogen isotope substitutions must preserve heavy-atom types in the panel. |
| InteractionIsotopesTest.donorMetadata | Check donor metadata after isotopic substitution. |
| InteractionIsotopesTest.radialContact | Check the radial contact consequences of the oxygen assignments. |
| DivergenceTest.asymmetricOrder | Storage must preserve the direction of relative entropy on unequal positive distributions. |
| DivergenceTest.smallDenominator | Positive denominators must retain finite log ratios even if direct division overflows. |
| SubFlexophoreTest.repeatedType | A repeated point type must keep its original parent after sorting. |
| SubFlexophoreTest.explicitSwap | The parent index must follow the node during an explicit swap. |
| SubFlexophoreTest.hardMask | Retain the hard pharmacophore mode across masked copies. |
| SubFlexophoreTest.duplicateControlHit | Rejecting an already stored control hit must leave counts unchanged. |
| RigidOverlapTest.copyBeforeEvaluation | A new rigid evaluator can be copied before its first evaluation. |
| RigidOverlapTest.separatePoses | Changes to a copied pose must leave the source transform untouched. |
| MolDistHistVizHelperTest.pointOnly | Center point coordinates without a backing molecule. |
| MolDistHistVizHelperTest.attachedCopy | Center coordinates on copied molecules. |
| MolDistHistVizHelperTest.emptyPoints | Empty point sets must be handled consistently. |
| MolDistHistVizHelperTest.pointOwnership | A change to merged points must leave the source untouched. |
| MolDistHistVizHelperTest.mergeMode | Preserve the pharmacophore mode during merging. |
| MolDistHistVizHelperTest.rejectingMerge | Rejecting an invalid merge must leave the source intact. |
| MolDistHistVizHelperTest.displaySites | Map displayed sites to their original category after compaction. |
| MolDistHistVizHelperTest.hydrogenOrdering | Assign weights independently of the explicit hydrogen order. |
| MolDistHistVizHelperTest.missingCategory | Check category lookup when sites have been removed. |
| ConformerSubsetTest.orderAndEdits | Reordered or edited reflected poses must keep their coordinates. |
| ConformerSubsetTest.interleavedPairs | Interleaved reflected poses must keep their sequence. |
| ConformerSubsetTest.orderedSubsets | Require the count, order and geometry of every nonempty ordered selection. |
| MmffHydrazoneTest.mappedChargeIncrements | Mapped hydrazone charges must agree across atom insertion orders. |
| MmffHydrazoneTest.singleTorsion | Require the second harmonic selected for C=N–N–H. |
| MmffHydrazoneTest.wholeMolecule | Check the energy at fixed geometry across the three MMFF variants. |
| ReactionSmilesTest.mappedAlleneReadBack | Preserve mapped axial stereo on a fresh parse. |
| ReactionSmilesTest.longerProduct | Handle a larger product after a shorter reactant using the same parser. |
| ReactionSmilesTest.mappedHydrogenStereo | Preserve atom mapping and handedness together when hydrogen is written. |
| StructureRotationTest.obliqueRingSubstituent | Rotate all atoms beyond an oblique bridge, including an attached ring. |
| StructureRotationTest.handednessAndEncoding | Preserve stereochemistry and encoding under a rigid rotation of the group. |
| StructureRotationTest.explicitHydrogens | Transport explicit H and D while keeping original indices. |
| FragmentPeakTest.uniform | Use the first size for a uniform chain and count its distinct fragment. |
| AromaticHydrogenTest.heterocycles | Check aromaticity and valence of heterocycles with explicit hydrogen. |
| AromaticHydrogenTest.fused | Preserve the aromatic graph across shared ring bonds. |
| AromaticHydrogenTest.mapped | Check mapped hydrogen identities together with aromaticity. |
| AromaticHydrogenTest.aromaticQuery | Require aromatic and saturated query targets to remain distinguishable. |
| TorsionRelevanceTest.descriptorBoundary | Preserve conformer discrimination after swapping stored bond endpoints. |
| TorsionRelevanceTest.proposalAngles | Keep the same seeded angular proposals with spectators present. |
| MacrocycleGeometryTest.invention | Recover E geometry after coordinate invention. |
| MacrocycleGeometryTest.independentSites | Respect independently constrained sites in the ring. |
| MacrocycleGeometryTest.nearlyLinear | Keep the geometry distinct where an almost straight bond limits parity assignment. |
| RingTemplateTest.winding | Check the total turn and closing edge of affected templates. |
| RingTemplateTest.masks | Check the affected bond masks against independent ring geometry. |
| RingTemplateTest.fiveTrans | Ensure a 24-membered ring with five E sites closes. |
| SmartsClosureTest.ringMembership | Preserve ring-bond conditions at the closing digit. |
| SmartsClosureTest.combined | Keep combined query conditions when the bond is closed. |
| SmartsClosureTest.reusedDigits | Do not leak query conditions when ring numbers are reused. |
| MmffAromaticResonanceTest.fiveMemberedRings | Use the same aromatic torsion rule for the two equivalent localized drawings. |
| MmffAromaticResonanceTest.fixedGeometry | Check the MMFF energy and forces at fixed coordinates. |
| MmffEmpiricalTorsionTest.aromaticClassControl | Apply the empirical second harmonic to the earlier aromatic control. |
| BondDirectionGradientTest.cartesianScores | Differentiate the normalized bond contribution in each Cartesian coordinate. |
| BondDirectionGradientTest.remappedCoordinates | Keep the gradient on the mapped donor or exit atoms. |
| BondDirectionGradientTest.undefinedAndAligned | Preserve the zero directional response at aligned geometry and handle a degenerate bond. |
| HydrogenAxisRemovalTest.freeOppositeEnd | Replace a removed allene wedge at the available end without disturbing adjacent stereocentres. |
| TerminalAcceptorGradientTest.terminalGroups | Check one-neighbour gradients at molecular acceptors. |
| TerminalAcceptorGradientTest.coordinateOrder | Preserve acceptor direction derivatives under coordinate permutations. |
| AcceptorGradientTest.otherBranches | Apply the transverse projection to the one-neighbour case in the existing control. |
| SmartsGuessTest.symbolLists | Detect positive symbol lists in both query-capable modes. |
| SmartsGuessTest.reaction | Reparse the complete reaction when an atom list reveals a query. |
| AcceptorSumGradientTest.spatialScores | Check each coordinate of the normalized sum against the displaced score. |
| AcceptorSumGradientTest.zeroLengthsAndCancellation | Check the zero convention separately for vanishing bonds or resultants. |
| AcceptorSumGradientTest.almostOpposite | Retain the large directional response for nearly cancelling contributions. |
| SmartsListHydrogenTest.automatic | Require positives for the redundant element list before testing the attached hydrogen exclusions. |
| PointContractTest.receptorRecords | Simple receptor records lose type and center in the static decoder. |
| PointContractTest.noOrientation | An identity rotation returns null for an aliphatic point. |
| DockPreparationTest.idoRefresh | Refreshing IdoScore retains the earlier ligand state. |
| CoordinateOverloadTest.defaultAlignment | The rigid shape overloads agree on zero for identical butane without features. Applying PR 192 by itself restores a score of one. |
| GenerationLimitTest.distanceProfile | The symmetric repulsion term changes the seeded 34-carbon returns from two and three to one and two under the same respective caps. |
| FlexibleFeatureTest.emptyFeatures | Zero features on both molecules give a nonfinite flexible score even when the pharmacophore weight is zero. |
| FlexibleFeatureTest.featureRotation | Centered rotations isolate the missing pharmacophore term in the flexible gradient. |
| FlexibleFeatureTest.weightedCenters | Unequal Gaussian widths need the same product integral in self and cross terms. |
| StringDelimiterTest.shortBracketSequences | Short bracket sequences also expose the missing opener check in nextClosing. |
| StringDelimiterTest.tagBounds | A missing opening tag can be treated as an offset into the input. |
| MmpComplexityTest.bondOrders | Rotated insertion orders still give nonzero complexity for a uniform chain. |
| MmpComplexityTest.freshAlcohol | An unprepared alcohol also exposes the missing helper step in complexity calculations. |
| MmpComplexityTest.smallGraphs | Chains of zero through three bonds hit invalid array sizes or indices. |
| MmpComplexityTest.symmetricGraphs | Symmetric benzene and neopentane give multiple fragment identities. |
| MmpPropertyStateTest.fresh | Fresh alcohols also undercount heavy atoms and fail during donor lookup. |
| IOCLTest.streamBoundary | A multibyte character split across two input buffers is decoded twice. |
| IOCLTest.channelEncoding | A channel buffer sized in characters overflows when the encoded text requires more bytes. |
| SubgraphPreparationTest.edited | Terminal weights also use stale neighbour state after chain extension. |
| SubgraphPreparationTest.explicitHydrogen | A leading ordinary hydrogen exposes the preparation step and index changes. |
| SubgraphPreparationTest.rings | Ring weights also access missing neighbour arrays. |
| EditorUndoTest.template | Installing a template also overwrites the pre-edit snapshot. |
| EditorUndoTest.open | Loading an RXN file loses the previous reaction before Undo. |
| EditorUndoTest.clear | Clearing the editor discards drawings before saving the snapshot. |
| EditorUndoTest.publicReplacement | Undo after programmatic reaction replacement uses unlaid-out coordinates. |
| EditorUndoTest.halogens | The X shortcut skips the snapshot and the query-editing guard. |
| EditorUndoTest.rings | Keyboard ring creation also bypasses the undo snapshot. |
| EditorStereoTest.reaction | The reaction layout path also reaches bond regeneration without parity helpers. |
| EditorStereoTest.explicitHydrogen | A labeled center with explicit hydrogen also requires valid helpers during layout. |
| AttributeDataTest.predictionOrder | Reusing the summarized response reverses the predictions for six training rows. |
| AttributeDataTest.summaryRows | Summary rows are bound to the old schema and can be printed with incorrect column labels. |
| NativeReaderTest.reactionPartners | Catalyst selection uses the same link offset. Bond conversion asserts on the first molecule. |
| NativeReaderTest.importedParity | The SEMA import assertion is also triggered for both marked configurations of CHBrClF. |
| ChemistryClipboardTest.componentOrder | Copying three components also loses graph content when the display order is reversed. |
| ChemistryViewStateTest.detached | Painting a detached view fails without inherited colours. |
| ChemistryViewStateTest.range | A negative bounds index throws despite the documented null result. |
| StructureViewTest.clear | An empty IDCode leaves a previously supplied graph visible. |
| StructureViewTest.staleSelection | Selection uses the old depictor after the display molecule is cleared. |
| DrawingSyntaxTest.attributeFidelity | XML attribute processing changes the original warning text. |
| DrawingSyntaxTest.textBoundary | A CDATA terminator inside a label breaks the XML document. |
| FragmentCancellationTest.throughGenerator | Generator initialization dereferences a missing conformer on cancellation. |
| BrightnessTest.brighterBounds | Near-one brightening factors overflow the channel range for black. |
| BrightnessTest.lasso | A black lasso can retain the background colour. |
| CommandFormatTest.datePrecision | The parser retains the clock millisecond field for inputs with no subsecond digits. |
| HighlightMixTest.ignoredMask | An incomplete mask affects label contrast without drawing a disk. |
| HighlightMixTest.translucentLabel | The label and its blended background can have the same colour. |
| HighlightMixTest.zeroRadius | A zero-radius second highlight can erase a valid first one. |
| PipeDeliveryTest.interrupted | Interrupted batch retrieval adds a null element and clears the interrupt flag. |
| PipeDeliveryTest.lastItem | A final item taken by another consumer leaves a null in the drained list. |
| CustomAtomInputTest.invalidHydrogen | An invalid replacement by hydrogen changes the label and subsequent editor defaults despite the refused substitution. |
| PruningRangeTest.disabledAfterDrag | A release after disabling the control repeats a previous drag notification. |
| SparseSupportTest.rename | Renaming a column leaves a stale lookup for the original name. |
| TorsionResourceTest.binsSurvive | Failed angle loading after a successful bin import leaves a zero angle on retry. |
| LatentScoreTest.settings | The earlier string round trip also loses an explicitly disabled centering option. |
| BoronSurfaceTest.polarFraction | Including isotopic hydrogen as a heavy neighbor changes the nonpolar denominator of the polar fraction. |
| BoronSurfaceTest.unsupportedTypes | Explicit D or T moves unsupported boron sites into fitted classes. |
| DependentCentersTest.extended | Palindromic chains with other halogens or longer branches also omit the newly distinguishable central configurations. |
| ModelRowIdentityTest.optionalMetadata | Cloning attempts to copy missing optional metadata. |
| ModelRowIdentityTest.partialTarget | Partially filled target rows are paired with incorrect metadata. |
| ModelRowIdentityTest.prediction | A correct prediction is attributed to subset position 3 instead of file record 85. |
| ModelRowIdentityTest.sharedRows | Repeated or shared selections can lose original row identities. |
| ModelRowIdentityTest.sorted | The order of source labels and indices is lost on sorting. |
| ModelRowIdentityTest.splits | Ordered and shuffled partitions discard source indices. |
| ModelRowIdentityTest.targets | Reuse of the target leaves stale row metadata. |
| BranchedCentersTest.pairedArms | The central orientation is missing when two distinct pairs of branches both become distinguishable. |
| ClipboardBlockTest.classicAdapter | The classic writer sends an unrepresentable block to the native adapter. |
| ClipboardBlockTest.largeReaction | A long embedded reaction code overflows the one-byte length field. |
| ClipboardBlockTest.lengthLimit | A 256-byte name is written with a length of zero. |
| ReactionTextTest.plainSmiles | Plain reaction SMILES are interpreted as a serialized Java object. |
| ChemicalTransferTest.moleculeFlavors | An advertised V3000 molecule transfer cannot be read by the drop adapter. |
| ChemicalTransferTest.reactionSmiles | The reaction SMILES flavor is reported as unsupported even though its data is transferred. |
| ChemicalTransferTest.v3000Query | A valid V3000 atom list query is dropped instead of being read with its alternatives intact. |
| CompoundBatchTest.pasteOrder | Pasting a batch at the same position reverses the incoming molecule order. |
| CompoundBatchTest.updateRanges | An append to a nonempty collection reports an end index before the start. |
| EditorStereoTest.hydrogenOrder | Hydrogen reordering can exchange mapped positions between the center and a separate component. |
| EditorStereoTest.queryHydrogenPolicy | Independent query hydrogen settings can leave the merged graph with positions that disagree with the retained fragment. |
| BondRingRangeTest.indexedBoundary | The indexed matcher also includes a twelve-membered ring in the eight through eleven range. |
| QueryEditorTest.disabledRingSize | A disabled size choice still excludes acyclic matches. |
| QueryEditorTest.halogens | Writing X before nitrogen drops the nitrogen from an allowed or excluded atom list. |
| QueryEditorTest.highestOxidation | Opening the highest supported oxidation state throws in the atom query editor. |
| FragmentOxidationTest.indexed | Indexed fragment matching also substitutes the oxidation state inferred from an incomplete graph for the explicit state. |
| ExcludedNeighbourTest.mixedNeighbours | An excluded neighbour can suppress constraints when required neighbours are also drawn. |
| ExcludedNeighbourTest.multipleSelection | The same exclusion count can drop a lower bound while editing multiple atoms. |
| SplitLibraryTest.oxygenInsertion | The public chemical space generator also loses the labelled acetyl group in both reactant orders. |
| WMFCommandsTest.copiedClip | Translating a child leaves its clip bounds in the old coordinate system, and its clip is used for the next parent label. |
| WMFCommandsTest.nestedCopies | Alternating nested graphics copies applies the wrong translations and colors to subsequent atom labels. |
| VerticalPanelTest.alignment | Horizontal and vertical alignment include the outer gaps in the available space, displacing centered and trailing components. |
| VerticalPanelTest.resize | Hiding the first button and shrinking a panel leaves a stale position on the last visible component. |
| ChemistryPopupTest.beforeContent | Right-clicking a read-only reaction view before any content has been supplied reads the missing depiction while building the save menu. |
| BondSelectionHydrogenTest.worker | The normal conversion worker catches the mask failure and returns no fragments for the two selected heavy bonds. |
| BondSelectionHydrogenTest.threonine | An explicit-hydrogen stereocenter needs the larger bond mask, current parities and preservation of the omitted wedge during the copy. |
| Molecule3dReuseTest.plainSource | After clearing a grown destination, an atom copied from a plain molecule must not inherit flags, a name or a partial charge from an earlier atom. |
| Molecule3dReuseTest.directAddAndTypedCopy | Direct addition and typed atom transfer after clearing must preserve the intended fields and leave the source independent. |
| MolfileListIdentityTest.labelledOxygen | Preserve the charge, isotope, element and map on an oxygen inclusion when reading both molfile revisions. |
| MolfileListIdentityTest.multipleElements | An inclusion list with two possible elements must not introduce an extra Markush attachment point. |
| MarkushQuerySelectionTest.terminalHeteroatom | A selected terminal nitrogen or oxygen must keep its list and degree restriction in either order of a mixed group. |
| FragmentDestinationTest.freshFragment | Copying a fragment into a new destination transfers its parent positions independently. |
| FragmentDestinationTest.reusedFragment | A shorter fragment replaces all old parent positions on reuse. |
| FragmentDestinationTest.unrelatedMapping | A source without a mapping clears the unrelated indices on a reused fragment. |
| VectorResidualTest.translatedCrossProducts | Check cross products of two translated vectors measured at different binary scales. |
| VectorResidualTest.integerResiduals | Account for the remaining residuals after the mean of a translated integer sample is represented in double precision. |
| VectorResidualTest.translatedPearson | A shifted Pearson coefficient needs both the variance and covariance corrections. |
| VisibilityDestinationTest.replace | An old mask of four hidden points on a view that shrinks to two points must not give a negative visible count. |
| VisibilityDestinationTest.transfer | At fixed size, visible indices must be derived from the copied source mask and remain independent. |
| RecursiveHydrogenTest.nestedCounts | A nested primary amine query must preserve the two-hydrogen restriction at the root and in a terminal position, excluding secondary and tertiary amines. |
| ClassifierRemapTest.oldCapacity | Two available labels beyond the old classifier limit must permit successful duplication and stable retries in the combined correction. |
| ClassifierRemapTest.exhaustedCapacity | A two-label remap with only one available slot must fail without growing the reactant list, including on retry. |
| EditorPendingTest.pendingFragments | A fragment array cleared before its first repaint must be empty until undo restores both original fragments. |
| ScaffoldPartitionTest.distinctSites | Keep exocyclic double bonds attached to distinct sites apart |
| ScaffoldPartitionTest.siteOrderPartition | Preserve site and order when comparing scaffold partitions |
| AtomListValenceTest.candidateCharge | Apply charge corrections to the same element as the valence lookup |
| AtomListValenceTest.nextValence | Select the next allowed valence for higher coordination |
| MixedAxisIdentityTest.mixedAllene | An allene and an axis must be inverted together |
| MixedAxisIdentityTest.threeSites | A shared atom and two axes preserve their joint configuration |
| MixedAxisIdentityTest.copyAndDecode | A canonical copy and decoded ID retain the relative group |
| BondAxisIdentityTest.singleAxis | The two orientations of one racemic axis share an identity |
| BondAxisIdentityTest.jointAndIndependent | Separate and shared axes have different configuration sets |
| BondAxisIdentityTest.orGroup | OR groups honor the selected distinction mode |
| RacemateStateTest.relativeGroups | Repeated racemization preserves existing relative groups |
| ReactionAlleneTest.eitherOwner | Either marker belongs to the allene center |
| ReactionAlleneTest.explicitGroupNumber | An implicit group cannot reuse an explicit group number |
| McsGrowthTest.equalMaxima | Loss of a tied alternative after pruning |
| FragmentBitArrayTest.generatedPairs | Bond membership disagrees with cached length after a generated copy |
| MolSubstitutionAuditTest.doubleBondAndTwoConstraints | Bond multiplicity and two constrained sites |
| MolSubstitutionAuditTest.isotopeRecordOrder | V2000 substitution before and after isotope records |
| MolSubstitutionAuditTest.neighbourKinds | Hydrogen, isotope and metal neighbors |
| MolSubstitutionAuditTest.plainHydrogenAndSix | Explicit hydrogen and six-neighbor convention |
| CanonicalAuditTest.rankFieldBoundaries | Split fields with 32 or more bits left over |
| CipAuditTest.roundedMassLimit | Explicit unresolved isotope tie after removing the premature mass comparison |
| PseudoStereoTest.terminalMethylPriority | Isotope comparison on another ligand arrangement |
| SmilesAuditTest.mappedAlanine | Isotope ordering in mapped SMILES |
| ScaleAuditTest.integerProducts | Scaled quaternions and integer Tanimoto |
| InteractionAuditTest.mixedMetalDerivatives | Coupled metal distance and angle corrections |
| ScaleGradientAuditTest.ionPairScale | Gradient scaling for an electrostatic pair |
| ScaleGradientAuditTest.oneStepConvergence | Reported convergence after a single step |
| MmpMassPanelTest.isotopeThreshold | Deuterium and tritium excluded from MMP cut eligibility and size |

A shared witness may stop at its first incorrect predicate. Each issue also
has its own focused regression. The rounded isotope tie remains unresolved
as detailed in the [CIP panel](cip-audit.md).

Five negative controls remove a failure, add an unknown null entry, turn
a regression into a pass, alter a failure location and break a control.
The [collector](../scripts/run_evidence.py) checks the report digest,
library and outcomes again. CI archives `challenge.json` with the other
reports. The ordinary JaCoCo and mutation numbers use the original suite.

## Testing a candidate

After building the pin and its tests locally, run the following with a
trusted candidate containing all the proposed fixes.

```sh
python3 scripts/challenge.py /absolute/path/to/openchemlib.jar
```

The candidate replaces the pinned JAR on the comparison classpath.
Only PilotTest.origin, which requires the path of the pinned JAR, is
omitted on a different JAR. A clean result requires every other test to
pass. A partially updated upstream build should report the remaining
differences. The command does not update the pin, approved references,
or receipts from verification. The comparison checks behavior within the
tested examples. A candidate passing all these assertions can still have
unrelated regressions.

## Checking a release that contains only some fixes

Use [candidate.py](../scripts/candidate.py) after verification has finished
and the test classes are stable. Supply a clean, separate OpenChemLib
checkout with one freshly built Maven JAR in its target directory.
Record the checkout revision, build command and JAR hash together. The
script checks the checkout identity and file stability. It cannot attest
that an arbitrary pre-existing JAR was built from the named source.

For the test revision with 3425 JUnit methods, the following release check
requires 1068 specific failures among 3424 portable methods. Four are
additional checks of io-006. A tied alternative gives a second failure
for mcs-004. The generated bond pairs add a second failure for bitarray-001.
The explicit and implicit group cases add two failures for molfile-003.
Repeated racemization adds one failure for racemate-001.
Seven further cases exercise canonical-007, including the [repeated axis follow-up](axis-counts.md).
Two further cases exercise moledit-004.
Two further cases exercise sar-001.
For docking-012, 3 additional checks are required.
For docking-013, 1 additional check is required.
For conformerset-002, 3 additional checks are required.
For statistics-001, 1 additional check is required.
For doublearray-002, 1 additional check is required.
For extfunc-010, 1 additional check is required.
For extfunc-011, 2 additional checks are required.
For wmf-001, 1 additional check is required.
For wmf-003, 2 additional checks are required.
For wmf-004, 1 additional check is required.
For wmf-005, 2 additional checks are required.
For chirality-004, 1 additional check is required.
For mutator-002, 1 additional check is required.
For mutator-003, 2 additional checks are required.
For mutator-005, 2 additional checks are required.
For mutator-006, 2 additional checks are required.
For mutator-007, 1 additional check is required.
For mutator-008, 1 additional check is required.
For mmffparam-001, 2 additional checks are required.
For mfun-002, 1 additional check is required.
For mfun-003, 1 additional check is required.
For boron-001, 6 additional checks are required.
For cip-003, 3 additional post-pin checks are required.
For dative-001, 1 additional check is required.
For dative-002, 1 additional check is required.
For dative-003, 3 additional checks are required.
For smiles-004, 5 additional checks are required.
For diastereo-001, 2 additional checks are required.
For diastereo-002, 1 additional check is required.
For hose-001, 2 additional checks are required.
For hose-002, 2 additional checks are required.
The first failure in `ShapePoseTest.rotationAndAxisDerivative` depends
on both rotation and Cartesian fixes. With phesamath-001 outstanding,
`identity:47` fails first regardless of phesamath-003. With the rotation
corrected and phesamath-003 outstanding, the later scalar assertion at
`rotationAndAxisDerivative:155` adds one required failure to the two
dedicated Cartesian regressions. With both fixes in place all three pass.
For docking-014, 1 additional check is required.
For mcsmap-001, 9 additional checks are required.
For interaction-008, 4 additional checks are required.
For divergence-001, 2 additional checks are required.
For subflex-001, 5 additional checks are required.
For subflex-002, 1 additional check is required.
For subflex-003, 1 additional check is required.
For alignmentshape-010, 2 additional checks are required.
For vizhelper-001, 3 additional checks are required.
For vizhelper-002, 3 additional checks are required.
For vizhelper-003, 3 additional checks are required.
For conformerset-003, 3 additional checks are required.
For mmffparam-002, 3 additional checks are required.
For smiles-005, 1 additional check is required.
For smiles-006, 1 additional check is required.
For smiles-007, 1 additional check is required.
For structurecalc-008, 3 additional checks are required.
For complexity-001, 1 additional check is required.
For smiles-008, 4 additional checks are required.
For rotation-006, 2 additional checks are required.
For inventor-001, 3 additional checks are required.
For inventor-002, 3 additional checks are required.
For smiles-009, 3 additional checks are required.
For mmffparam-003, 3 additional checks are required.
For phesamath-004, 3 additional checks are required.
For stereobond-004, 1 additional check is required.
For phesamath-005, 3 additional checks are required.
For smiles-010, 2 additional checks and the shared check below are required.
For phesamath-006, 3 additional checks are required.
The shared AcceptorGradientTest.otherBranches assertion fails first
at line 81 when phesamath-005 remains. If only phesamath-006 remains
it fails at line 78 on a later loop iteration. The method is counted
once. Both, either and neither proposal were checked against the
same corrected expectations.
For smiles-011 the additional check is shared with smiles-010.
SmartsListHydrogenTest.automatic fails in examples at line 24 while
smiles-010 is missing and line 25 if only smiles-011 is missing.
Count the failure once when both are missing. The two isolated builds,
three unchanged builds and combined proposals gave the expected sites.
For shape-002, 1 additional check is required.
For ppoint-003, 1 additional check is required.
For docking-001, 1 additional check is required.
For shape-001, 1 additional check is required.
For selforganizer-004, 1 additional check is required.
For alignmentshape-011, 3 additional checks are required.
For stringfunctions-001, 2 additional checks are required.
For mmp-011, 4 additional checks are required.
For mmp-012, 1 additional check is required.
For iocl-001, 2 additional checks are required.
For subgraph-005, 3 additional checks are required.
For editorundo-001, 6 additional checks are required.
For editorstereo-001, 4 additional checks are required.
For smiledata-001, 2 additional checks are required.
For nativemdl-001, 2 additional checks are required.
For chemistryview-001, 1 additional check is required.
For chemistryview-002, 3 additional checks are required.
For structureview-001, 2 additional checks are required.
For cdx-015, 2 additional checks are required.
For rigidfragment-005, 1 additional check is required.
For colorhelper-001, 2 additional checks are required.
For formatter-001, 1 additional check is required.
For highlightmix-001, 3 additional checks are required.
For pipeline-001, 2 additional checks are required.
For customatom-001, 1 additional check is required.
For pruningbar-001, 1 additional check is required.
For tablemodel-001, 1 additional check is required.
For torsion-005, 1 additional check is required.
For regparams-001, 1 additional check is required.
For surfacearea-001, 2 additional checks are required.
For enumeration-004, 1 additional check is required.
For modelxy-001, 7 additional checks are required.
For enumeration-004, 1 additional check is required.
For clipboard-002, 3 additional checks are required.
For clipboard-001, 1 additional check is required.
For dnd-001, 3 additional checks are required.
For compoundcollection-001, 2 additional checks are required.
For substructure-004, 1 additional check is required.
For queryeditor-001, 3 additional checks are required.
For substructure-005, 1 additional check is required.
For queryeditor-002, 2 additional checks are required.
For syncreator-001, 1 additional check is required.
For wmf-007, 2 additional checks are required.
For verticalflow-001, 2 additional checks are required.
For bondvector-002, 2 additional checks are required.
For molecule3d-001, 2 additional checks are required.
For molfile-006, 2 additional checks are required.
For markush-003, 1 additional check is required.
For smilecov-001, 3 additional checks are required.
For hidden-006, 2 additional checks are required.
For smiles-013, 1 additional check is required.
For reaction-016, 2 additional checks are required.
For editorstate-002, 1 additional check is required.
Every other named ID below has one failure.

The srsearch-004 and cip-003 entries apply only to fca222ea and
4a80692d. The pin passes the [product-mode check](subreaction.md)
and all four [explicit H checks](explicit-hydrogen-cip.md). Omit both
options for any other candidate. An
unexpected pass, a different failure site or a failed paired control
rejects the comparison.

```sh
.cache/venv/bin/python scripts/candidate.py "$OCL_RELEASE" \
    --outstanding correlation-001 --outstanding doublearray-001 \
    --outstanding doublearray-002 --outstanding doublearray-003 \
    --outstanding doublearray-004 --outstanding graph-003 \
    --outstanding graph-004 --outstanding molfile-002 \
    --outstanding rxn-002 --outstanding io-004 \
    --outstanding io-005 --outstanding coordinates-001 \
    --outstanding io-006 --outstanding flexophore-001 \
    --outstanding flexophore-002 --outstanding flexophore-004 \
    --outstanding search-002 --outstanding search-003 \
    --outstanding search-004 --outstanding search-005 \
    --outstanding search-006 --outstanding search-007 \
    --outstanding enumeration-001 --outstanding enumeration-002 \
    --outstanding enumeration-003 --outstanding force-007 \
    --outstanding endian-001 --outstanding endian-002 \
    --outstanding doublevec-001 --outstanding doublevec-002 \
    --outstanding doublevec-003 --outstanding angle-001 \
    --outstanding angle-002 --outstanding angle-003 \
    --outstanding idparser-001 --outstanding idparser-002 \
    --outstanding idparser-003 --outstanding idparser-004 \
    --outstanding bondlength-001 --outstanding bondlength-002 \
    --outstanding ring-001 --outstanding ring-002 \
    --outstanding indexed-001 --outstanding indexed-002 \
    --outstanding indexed-003 --outstanding indexed-004 \
    --outstanding indexed-005 --outstanding force-008 \
    --outstanding geometry-001 --outstanding canonizerutil-001 \
    --outstanding tautomer-001 --outstanding tautomer-002 \
    --outstanding tautomer-003 --outstanding oxidation-001 \
    --outstanding oxidation-002 --outstanding oxidation-003 \
    --outstanding atomfunc-001 --outstanding atomfunc-002 \
    --outstanding atomfunc-003 --outstanding atomfunc-004 \
    --outstanding atomfunc-005 --outstanding molecule3d-001 \
    --outstanding molecule3d-002 --outstanding molecule3d-003 \
    --outstanding molecule3d-004 --outstanding molecule3d-005 \
    --outstanding molecule3d-006 --outstanding atomedit-001 \
    --outstanding atomedit-002 --outstanding atomedit-003 \
    --outstanding atomedit-004 --outstanding atomedit-005 \
    --outstanding canonical-002 --outstanding canonical-003 \
    --outstanding canonical-004 --outstanding canonical-005 \
    --outstanding canonical-006 --outstanding hassembly-001 \
    --outstanding hassembly-002 --outstanding hassembly-003 \
    --outstanding graphedit-001 --outstanding graphedit-003 \
    --outstanding names-001 --outstanding names-002 \
    --outstanding names-003 --outstanding stereoedit-001 \
    --outstanding stereoedit-002 --outstanding stereoedit-003 \
    --outstanding stereoedit-004 --outstanding graphedit-004 \
    --outstanding pdb-006 --outstanding pdb-007 \
    --outstanding pdb-008 --outstanding pdb-009 \
    --outstanding pdb-010 --outstanding pdb-011 \
    --outstanding pdb-012 --outstanding graphedit-005 \
    --outstanding tautomer-004 --outstanding tautomer-005 \
    --outstanding arrayutils-001 --outstanding arrayutils-002 \
    --outstanding arrayutils-003 --outstanding pdb-013 \
    --outstanding pdb-014 --outstanding pdb-015 \
    --outstanding pdb-016 --outstanding pdb-017 \
    --outstanding pdb-018 --outstanding rotation-001 \
    --outstanding rotation-002 --outstanding rotation-003 \
    --outstanding rotation-004 --outstanding rotation-005 \
    --outstanding functional-001 --outstanding functional-002 \
    --outstanding force-009 --outstanding force-010 \
    --outstanding mmcif-001 --outstanding mmcif-002 \
    --outstanding mmcif-003 --outstanding mmcif-004 \
    --outstanding mmcif-005 --outstanding mmcif-006 \
    --outstanding mmcif-007 --outstanding force-011 \
    --outstanding force-012 --outstanding drawing-001 \
    --outstanding drawing-002 --outstanding drawing-003 \
    --outstanding drawing-004 --outstanding drawing-005 \
    --outstanding reaction-006 --outstanding reaction-007 \
    --outstanding reaction-008 --outstanding reaction-009 \
    --outstanding force-013 --outstanding force-014 \
    --outstanding dwar-001 --outstanding dwar-002 \
    --outstanding dwar-003 --outstanding dwar-004 \
    --outstanding dwar-005 --outstanding dwar-006 \
    --outstanding dwar-007 --outstanding dwar-008 \
    --outstanding dwar-009 --outstanding dwar-010 \
    --outstanding reactionindex-001 --outstanding reactionindex-002 \
    --outstanding reactionindex-003 --outstanding reactionindex-004 \
    --outstanding force-015 --outstanding force-016 \
    --outstanding depictview-001 --outstanding depictview-002 \
    --outstanding depictview-003 --outstanding depictview-004 \
    --outstanding depictview-005 --outstanding depictview-006 \
    --outstanding binarydecoder-001 --outstanding binaryencoder-001 \
    --outstanding transformer-001 --outstanding transformer-002 \
    --outstanding transformer-003 --outstanding transformer-004 \
    --outstanding force-017 --outstanding force-018 \
    --outstanding markush-001 --outstanding markush-002 \
    --outstanding markush-003 --outstanding markush-004 \
    --outstanding abstractparser-001 --outstanding abstractparser-002 \
    --outstanding abstractparser-003 --outstanding mol2-001 \
    --outstanding mol2-002 --outstanding mol2-003 \
    --outstanding mol2-004 --outstanding mol2-005 \
    --outstanding mol2-006 --outstanding reaction-010 \
    --outstanding reaction-011 --outstanding reaction-012 \
    --outstanding reaction-013 --outstanding reaction-014 \
    --outstanding docking-004 --outstanding expmap-001 \
    --outstanding rotationderivatives-001 --outstanding docking-005 \
    --outstanding docking-006 --outstanding bitsettree-001 \
    --outstanding bitsettree-002 --outstanding bitsettree-003 \
    --outstanding bitsettree-004 --outstanding bitsettree-005 \
    --outstanding bitsettree-006 --outstanding stereobond-001 \
    --outstanding stereobond-002 --outstanding stereobond-003 \
    --outstanding docking-007 --outstanding docking-008 \
    --outstanding ppoint-001 --outstanding ppoint-002 \
    --outstanding ppoint-003 --outstanding ppoint-004 \
    --outstanding ppoint-005 --outstanding ppoint-006 \
    --outstanding shape-004 --outstanding shape-005 \
    --outstanding shape-006 --outstanding shape-007 \
    --outstanding mcs-001 --outstanding mcs-002 \
    --outstanding mcs-003 --outstanding fragmentlist-001 \
    --outstanding fragmentlist-002 --outstanding fragmentlist-003 \
    --outstanding alignmentshape-007 --outstanding alignmentshape-008 \
    --outstanding alignmentshape-009 --outstanding mcs-004 \
    --outstanding srsearch-001 --outstanding srsearch-002 \
    --outstanding srsearch-003 --outstanding intarray-001 \
    --outstanding intarray-002 --outstanding intarray-003 \
    --outstanding intarray-004 --outstanding intarray-005 \
    --outstanding fraggen-001 --outstanding fraggen-002 \
    --outstanding fraggen-003 --outstanding fraggen-004 \
    --outstanding conformergen-001 --outstanding conformergen-002 \
    --outstanding conformergen-003 --outstanding conformergen-004 \
    --outstanding bitarray-001 --outstanding bitarray-002 \
    --outstanding bitarray-003 --outstanding rxsearch-001 \
    --outstanding rxsearch-002 --outstanding rxsearch-003 \
    --outstanding rigidfragment-001 --outstanding rigidfragment-002 \
    --outstanding rigidfragment-003 --outstanding sd-004 \
    --outstanding sd-005 --outstanding molfile-003 \
    --outstanding reactor-001 --outstanding reactor-002 \
    --outstanding reactor-003 --outstanding reactor-004 \
    --outstanding reactor-006 --outstanding racemate-001 \
    --outstanding reaction-015 --outstanding subgraph-001 \
    --outstanding subgraph-002 --outstanding subgraph-003 \
    --outstanding conformergen-005 --outstanding rigidfragment-004 \
    --outstanding disthist-001 --outstanding disthist-002 \
    --outstanding disthist-003 --outstanding canonical-007 \
    --outstanding selforganizer-001 --outstanding selforganizer-002 \
    --outstanding selforganizer-003 --outstanding ppnode-001 \
    --outstanding ppnode-002 --outstanding ppnode-003 \
    --outstanding ppnode-004 --outstanding ppnode-005 \
    --outstanding ppnode-006 --outstanding ppnode-007 \
    --outstanding ppnode-008 --outstanding matrix-003 \
    --outstanding matrix-004 --outstanding matrix-005 \
    --outstanding matrix-006 --outstanding extfunc-001 \
    --outstanding extfunc-002 --outstanding extfunc-003 \
    --outstanding extfunc-004 --outstanding selforganizer-004 \
    --outstanding selforganizer-005 --outstanding selforganizer-006 \
    --outstanding extfunc-005 --outstanding extfunc-006 \
    --outstanding extfunc-007 --outstanding extfunc-008 \
    --outstanding extfunc-009 --outstanding compoundfile-001 \
    --outstanding compoundfile-002 --outstanding compoundfile-003 \
    --outstanding compoundfile-004 --outstanding compoundfile-005 \
    --outstanding compoundfile-006 --outstanding compoundfile-007 \
    --outstanding compoundfile-008 --outstanding compoundfile-009 \
    --outstanding matrix-007 --outstanding polygon-001 \
    --outstanding interaction-004 --outstanding interaction-005 \
    --outstanding interaction-006 --outstanding interaction-007 \
    --outstanding intvec-001 --outstanding intvec-002 \
    --outstanding intvec-003 --outstanding intvec-004 \
    --outstanding intvec-005 --outstanding intvec-006 \
    --outstanding intvec-007 --outstanding intvec-008 \
    --outstanding intvec-009 --outstanding arraycalc-001 \
    --outstanding arraycalc-002 --outstanding arraycalc-003 \
    --outstanding arraycalc-004 --outstanding arraycalc-005 \
    --outstanding arraycalc-006 --outstanding intvec-010 \
    --outstanding intvec-011 --outstanding intvec-012 \
    --outstanding intvec-013 --outstanding intvec-014 \
    --outstanding intvec-015 --outstanding intvec-016 \
    --outstanding intvec-017 --outstanding moledit-001 \
    --outstanding moledit-002 --outstanding moledit-003 \
    --outstanding force-019 --outstanding force-020 \
    --outstanding arraycalc-007 --outstanding arraycalc-008 \
    --outstanding arraycalc-009 --outstanding arraycalc-010 \
    --outstanding arraycalc-011 --outstanding arraycalc-012 \
    --outstanding moledit-004 --outstanding sar-001 \
    --outstanding bytevec-001 --outstanding bytevec-002 \
    --outstanding bytevec-003 --outstanding bytevec-004 \
    --outstanding bytevec-005 --outstanding bytevec-006 \
    --outstanding docking-009 --outstanding docking-010 \
    --outstanding docking-011 --outstanding conformerset-002 \
    --outstanding docking-013 --outstanding docking-012 \
    --outstanding rdfile-001 --outstanding rdfile-002 \
    --outstanding rdfile-003 --outstanding rdfile-004 \
    --outstanding rdfile-005 --outstanding rdfile-006 \
    --outstanding rdfile-007 --outstanding histogram-001 \
    --outstanding histogram-002 --outstanding histogram-003 \
    --outstanding histogram-004 --outstanding histogram-005 \
    --outstanding histogram-006 --outstanding histogram-007 \
    --outstanding structurecalc-001 --outstanding structurecalc-002 \
    --outstanding structurecalc-003 --outstanding structurecalc-004 \
    --outstanding structurecalc-005 --outstanding extfunc-010 \
    --outstanding extfunc-011 --outstanding extfunc-012 \
    --outstanding moldisthist-001 --outstanding moldisthist-002 \
    --outstanding moldisthist-003 --outstanding moldisthist-004 \
    --outstanding moldisthist-005 --outstanding moldisthist-006 \
    --outstanding moldisthist-007 --outstanding moldisthist-008 \
    --outstanding moldisthist-009 --outstanding statistics-001 \
    --outstanding statistics-002 --outstanding statistics-003 \
    --outstanding statistics-004 --outstanding statistics-005 \
    --outstanding statistics-006 --outstanding structurecalc-006 \
    --outstanding structurecalc-007 --outstanding moldisthist-010 \
    --outstanding moldisthist-011 --outstanding matrix-008 \
    --outstanding matrix-009 --outstanding matrix-010 \
    --outstanding matrix-011 --outstanding matrix-012 \
    --outstanding matrix-013 --outstanding wmf-001 \
    --outstanding wmf-002 --outstanding wmf-003 \
    --outstanding wmf-004 --outstanding wmf-005 \
    --outstanding wmf-006 --outstanding flexmatch-001 \
    --outstanding flexmatch-002 --outstanding flexmatch-003 \
    --outstanding flexmatch-004 --outstanding flexmatch-005 \
    --outstanding flexmatch-006 --outstanding flexmatch-007 \
    --outstanding flexmatch-008 --outstanding flexmatch-009 \
    --outstanding mapper-001 --outstanding mapper-002 \
    --outstanding mapper-003 --outstanding mapper-004 \
    --outstanding mapper-005 --outstanding mapper-006 \
    --outstanding flexmatch-010 --outstanding chirality-004 \
    --outstanding scaffold-001 --outstanding scaffold-002 \
    --outstanding mutator-001 --outstanding mutator-002 \
    --outstanding mutator-003 --outstanding mutator-004 \
    --outstanding mutator-005 --outstanding mutator-006 \
    --outstanding mutator-007 --outstanding mutator-008 \
    --outstanding treewalk-001 --outstanding treewalk-002 \
    --outstanding treewalk-003 --outstanding treewalk-004 \
    --outstanding mmffparam-001 --outstanding mfun-001 \
    --outstanding mfun-002 --outstanding mfun-003 \
    --outstanding mfun-004 --outstanding mfun-005 \
    --outstanding mfun-006 --outstanding torsion-004 \
    --outstanding frag3d-001 --outstanding frag3d-002 \
    --outstanding frag3d-003 --outstanding frag3d-004 \
    --outstanding boron-001 --outstanding hidden-001 \
    --outstanding hidden-002 --outstanding hidden-003 \
    --outstanding hidden-004 --outstanding hidden-005 \
    --outstanding volumegaussian-001 --outstanding volumegaussian-002 \
    --outstanding volumegaussian-003 --outstanding volumegaussian-004 \
    --outstanding ptree-001 --outstanding ptree-002 \
    --outstanding ptree-003 --outstanding ptree-004 \
    --outstanding ptree-005 --outstanding ptree-006 \
    --outstanding ptree-007 --outstanding ptree-008 \
    --outstanding ptree-009 --outstanding ptree-010 \
    --outstanding ptree-011 --outstanding dative-001 \
    --outstanding dative-002 --outstanding dative-003 \
    --outstanding mmp-005 --outstanding mmp-006 \
    --outstanding mmp-007 --outstanding mmp-008 \
    --outstanding mmp-009 --outstanding smiles-004 \
    --outstanding synthon-001 --outstanding synthon-002 \
    --outstanding synthon-003 --outstanding pptriangle-001 \
    --outstanding pptriangle-002 --outstanding pptriangle-003 \
    --outstanding pptriangle-004 --outstanding diastereo-001 \
    --outstanding diastereo-002 --outstanding descriptor-005 \
    --outstanding phesaopt-001 --outstanding phesaopt-002 \
    --outstanding geometrycalc-001 --outstanding geometrycalc-002 \
    --outstanding molgrid-001 --outstanding molgrid-002 \
    --outstanding hose-001 --outstanding hose-002 \
    --outstanding cdx-001 --outstanding cdx-002 \
    --outstanding cdx-003 --outstanding cdx-004 \
    --outstanding descrouting-001 --outstanding descrouting-002 \
    --outstanding descrouting-003 --outstanding phesamath-001 \
    --outstanding phesamath-002 --outstanding phesamath-003 \
    --outstanding docking-014 --outstanding precision-001 \
    --outstanding precision-002 --outstanding fragsearch-001 \
    --outstanding fragsearch-002 --outstanding fragsearch-003 \
    --outstanding fragsearch-004 --outstanding fragsearch-005 \
    --outstanding fragsearch-006 --outstanding fragsearch-007 \
    --outstanding fragsearch-008 --outstanding interaction-008 \
    --outstanding smilemath-001 --outstanding smilemath-002 \
    --outstanding smilemath-003 --outstanding smilemath-004 \
    --outstanding smilemath-005 --outstanding mcsmap-001 \
    --outstanding cdx-005 --outstanding cdx-006 \
    --outstanding cdx-007 --outstanding cdx-008 \
    --outstanding cdx-009 --outstanding cdx-010 \
    --outstanding cdx-011 --outstanding cdx-012 \
    --outstanding cdx-013 --outstanding cdx-014 \
    --outstanding divergence-001 --outstanding divergence-002 \
    --outstanding subflex-001 --outstanding subflex-002 \
    --outstanding subflex-003 --outstanding alignmentshape-010 \
    --outstanding smilearray-001 --outstanding smilearray-002 \
    --outstanding vizhelper-001 --outstanding vizhelper-002 \
    --outstanding vizhelper-003 --outstanding rescale-001 \
    --outstanding rescale-002 --outstanding smileroot-001 \
    --outstanding smileroot-002 --outstanding conformerset-003 \
    --outstanding molfile-004 --outstanding rxn-003 \
    --outstanding rxn-004 --outstanding rxn-005 \
    --outstanding rxn-006 --outstanding smilecorr-001 \
    --outstanding smilecorr-002 --outstanding smilecorr-003 \
    --outstanding quickselect-001 --outstanding mmffparam-002 \
    --outstanding arrayrows-001 --outstanding depiction-002 \
    --outstanding depiction-003 --outstanding svg-001 \
    --outstanding svg-002 --outstanding svg-003 \
    --outstanding svg-004 --outstanding svg-005 \
    --outstanding svg-006 --outstanding smiles-005 \
    --outstanding smiles-006 --outstanding smiles-007 \
    --outstanding structurecalc-008 --outstanding complexity-001 \
    --outstanding smiles-008 --outstanding complexity-002 \
    --outstanding depiction-004 --outstanding depiction-005 \
    --outstanding depiction-006 --outstanding svg-007 \
    --outstanding rotation-006 --outstanding inventor-001 \
    --outstanding bondvector-001 --outstanding inventor-002 \
    --outstanding smiles-009 --outstanding mmffparam-003 \
    --outstanding mcs-005 --outstanding mcs-006 \
    --outstanding mcs-007 --outstanding shredder-001 \
    --outstanding shredder-002 --outstanding shredder-003 \
    --outstanding phesamath-004 --outstanding stereobond-004 \
    --outstanding phesamath-005 --outstanding smiles-010 \
    --outstanding structurecalc-009 --outstanding structurecalc-010 \
    --outstanding phesamath-006 --outstanding smiles-011 \
    --outstanding molfile-005 --outstanding dbreaction-001 \
    --outstanding rss-001 --outstanding rxncodec-001 \
    --outstanding aromaticity-001 --outstanding aromaticity-002 \
    --outstanding rxsearch-004 --outstanding search-008 \
    --outstanding inventor-003 --outstanding docking-015 \
    --outstanding ode-001 --outstanding ode-002 \
    --outstanding phesa-table-001 --outstanding docking-016 \
    --outstanding selforganizer-007 --outstanding ring-004 \
    --outstanding extfunc-013 --outstanding automap-001 \
    --outstanding search-009 --outstanding ppnode-009 \
    --outstanding conformergen-006 --outstanding flexogen-001 \
    --outstanding shape-008 --outstanding shape-009 \
    --outstanding chemspace-001 --outstanding syncreator-001 \
    --outstanding disthist-004 --outstanding flexentity-001 \
    --outstanding structurecalc-011 --outstanding molecule3d-007 \
    --outstanding conformergen-007 --outstanding alignmentshape-011 \
    --outstanding docking-017 --outstanding descriptor-006 \
    --outstanding descriptor-007 --outstanding descriptor-008 \
    --outstanding fragmentestimate-001 --outstanding conformergen-008 \
    --outstanding graphwalker-001 --outstanding smiles-012 \
    --outstanding mmcif-008 --outstanding pdb-019 \
    --outstanding pls-001 --outstanding som-001 \
    --outstanding som-002 --outstanding som-003 \
    --outstanding stringfunctions-001 --outstanding knn-001 \
    --outstanding similaritymc-001 --outstanding clusterer-001 \
    --outstanding linear-002 --outstanding fractal-001 \
    --outstanding fractal-002 --outstanding fragmentids-001 \
    --outstanding overlap-001 --outstanding overlap-002 \
    --outstanding mmp-010 --outstanding mmp-014 \
    --outstanding mmp-011 --outstanding mmp-012 \
    --outstanding clusterkey-001 --outstanding diversity-001 \
    --outstanding intqueue-001 --outstanding window-001 \
    --outstanding fragmentgraph-001 --outstanding ptree-012 \
    --outstanding sar-002 --outstanding subgraph-004 \
    --outstanding subgraph-005 --outstanding chirality-005 \
    --outstanding iocl-001 --outstanding editorstate-001 \
    --outstanding editorstereo-001 --outstanding editorundo-001 \
    --outstanding smilechol-001 --outstanding smilelu-001 \
    --outstanding smilesvd-001 --outstanding smiledata-001 \
    --outstanding nativemdl-001 --outstanding cdx-015 \
    --outstanding chemistryview-001 --outstanding chemistryview-002 \
    --outstanding structureview-001 --outstanding pharmgraph-001 \
    --outstanding rigidfragment-005 --outstanding commandline-001 \
    --outstanding formatter-001 --outstanding smilegauss-001 \
    --outstanding smilemixture-001 --outstanding colorhelper-001 \
    --outstanding highlightmix-001 --outstanding pipeline-001 \
    --outstanding boxcox-001 --outstanding pls-002 \
    --outstanding regparams-001 --outstanding hashsetint-001 \
    --outstanding matrixsparse-001 --outstanding tablemodel-001 \
    --outstanding customatom-001 --outstanding pruningbar-001 \
    --outstanding torsion-005 --outstanding smileforest-001 \
    --outstanding smiletrainer-001 --outstanding smiletree-001 \
    --outstanding surfacearea-001 --outstanding enumeration-004 \
    --outstanding sketch-001 --outstanding sketch-002 \
    --outstanding sketch-003 --outstanding analyticalsvr-001 \
    --outstanding modelxy-001 --outstanding clipboard-001 \
    --outstanding clipboard-002 --outstanding smilenn-001 \
    --outstanding histogram-008 --outstanding median-001 \
    --outstanding dnd-001 --outstanding smilebbd-001 \
    --outstanding smilekernel-001 --outstanding smilekmeans-001 \
    --outstanding parserutils-001 --outstanding parserutils-002 \
    --outstanding compoundcollection-001 --outstanding quicksort-001 \
    --outstanding smileheap-001 --outstanding smilebasis-001 \
    --outstanding smilecomplex-001 --outstanding queryeditor-001 \
    --outstanding substructure-004 --outstanding mmffparam-004 \
    --outstanding smilelinkage-001 --outstanding smilepdist-001 \
    --outstanding spanningtree-001 --outstanding queryeditor-002 \
    --outstanding substructure-005 --outstanding goodturing-001 \
    --outstanding smileminimum-001 --outstanding smileweights-001 \
    --outstanding modelerror-001 --outstanding smilelanczos-001 \
    --outstanding wmf-007 --outstanding errorreport-001 \
    --outstanding uniquelist-001 --outstanding slidingwindow-001 \
    --outstanding verticalflow-001 --outstanding bondvector-002 \
    --outstanding frag3d-005 --outstanding structureselection-001 \
    --outstanding molfile-006 --outstanding smilecov-001 \
    --outstanding hidden-006 --outstanding smiles-013 \
    --outstanding docking-018 --outstanding ring-005 \
    --outstanding reaction-016 --outstanding canonical-008 \
    --outstanding canonical-009 --outstanding canonical-010 \
    --outstanding hidden-007 --outstanding vizhelper-004 \
    --outstanding editorstate-002 --outstanding numerical-001 \
    --outstanding cdx-016 --outstanding ring-006 \
    --outstanding mmp-015 --outstanding complexity-003 \
    --outstanding reaction-017 --outstanding reaction-018 \
    --outstanding reaction-019 --outstanding pdb-020 \
    --outstanding smilemixture-002 --outstanding smilepair-001 \
    --outstanding pdb-021 --outstanding chirality-006 \
    --outstanding torsion-006 --outstanding chirality-007 \
    --outstanding numerical-002 --outstanding numerical-003 \
    --outstanding docking-019 --outstanding scale-001 \
    --outstanding numbercodec-001 --outstanding spiro-001 \
    --outstanding byteorder-001 --outstanding doubleformat-001 \
    --outstanding linefind-001 --outstanding pointgrid-001 \
    --outstanding functional-003 --outstanding pdb-022 \
    --outstanding pdb-023 --outstanding canonical-012 \
    --outstanding canonical-013 --outstanding regparams-002 \
    --outstanding som-004 --outstanding som-005 \
    --outstanding som-006 --outstanding canonical-014 \
    --outstanding canonical-015 --outstanding force-021 \
    --outstanding torsion-007 --outstanding torsion-008 \
    --outstanding torsion-009 --outstanding mapper-007 \
    --outstanding srsearch-004 --outstanding cip-003
```

Use no outstanding IDs for a build expected to pass every proposed
correction. A named finding must fail at its recorded site. An unexpected
pass, a different failure, a missing or additional method, or a failing
control stops the comparison. No wildcard or blanket allowance for other
tests is provided. The pin-specific JAR origin test is omitted.

The pilot runner is compiled in a temporary directory with the candidate
version and commit. The expected envelope label is changed only in memory.
All 36 response payloads, independent facts and 52 state traces are checked.
The reference files and approval state are never written. Avoid concurrent
Maven cleans while the candidate comparison is using compiled test classes.
This includes `project.py mutation-java` and `coverage-java`. Even with
a cached reference JAR their build step removes the pilot target directory
and compiles the test classes again. Finish those commands before starting
a comparison in the same checkout. Missing nested test classes can
otherwise look like changed chemistry.
