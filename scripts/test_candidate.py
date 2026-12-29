"""Negative controls for the candidate-only comparison."""

import unittest

import candidate
import challenge
from common import read


class CandidateComparison(unittest.TestCase):
    def test_strict_default(self):
        expected = candidate.expected_outcomes([])
        self.assertEqual(challenge.methods() - {"PilotTest.origin"}, set(expected))
        self.assertEqual({"pass"}, set(expected.values()))
        candidate.compare_tests(expected, expected.copy())

    def test_registry(self):
        for ids in (["graph-001", "graph-001"], ["not-a-finding"]):
            with self.subTest(ids=ids), self.assertRaises(ValueError):
                candidate.expected_outcomes(ids)

    def test_related_substitution_failures(self):
        expected = candidate.expected_outcomes(["io-006"])
        self.assertEqual(5, sum(v != "pass" for v in expected.values()))
        self.assertEqual("pass", expected["MolSubstitutionAuditTest.neighboursAndReuse"])
        for key, value in expected.items():
            if value != "pass":
                with self.assertRaises(ValueError):
                    candidate.compare_tests(expected, {**expected, key: "pass"})

    def test_post_pin_regression(self):
        for finding, control, count in (
            ("srsearch-004", "SubreactionTest.modeControls", 1),
            ("cip-003", "ExplicitHydrogenCipTest.isotopeControls", 4),
        ):
            cases, revisions = candidate.post_pin[finding]
            self.assertEqual(count, len(cases))
            for rev in (None, "0" * 40, candidate.lock["sha"]):
                with self.assertRaises(ValueError):
                    candidate.expected_outcomes([finding], rev)
            for rev in revisions:
                clean = candidate.expected_outcomes([], rev)
                expected = candidate.expected_outcomes([finding], rev)
                self.assertEqual(cases, {k: v for k, v in expected.items() if v != "pass"})
                self.assertEqual("pass", expected[control])
                candidate.compare_tests(expected, expected.copy())
                for test, failure in cases.items():
                    self.assertEqual("pass", clean[test])
                    for change in ({test: "pass"}, {test: failure + "0"}, {control: failure}):
                        with self.assertRaises(ValueError):
                            candidate.compare_tests(expected, {**expected, **change})

    def test_related_fragment_failures(self):
        for finding, cases in (
            ("mcs-004", {"McsGrowthTest.branchOrder", "McsGrowthTest.equalMaxima"}),
            ("docking-012", {
                "MetalCoordinationTest.axialFirst",
                "MetalCoordinationTest.tiltedRamp",
                "MetalCoordinationTest.equatorialFirst",
                "MetalCoordinationTest.equatorialPlane",
            }),
            ("docking-013", {
                "DockingStrainTest.stretchedBond",
                "DockingStrainTest.reportOrder",
            }),
            ("conformerset-002", {
                "ConformerIndexTest.centralBond",
                "ConformerIndexTest.separatedTorsions",
                "ConformerIndexTest.atomAndBondOrder",
                "ConformerIndexTest.largestFragment",
            }),
            ("statistics-001", {
                "SummaryStatisticsTest.signedBounds",
                "SummaryStatisticsTest.tinyValues",
            }),
            ("doublearray-002", {
                "DoubleArrayAuditTest.appendAfterRead",
                "SummaryStatisticsTest.appendAfterSummary",
            }),
            ("extfunc-010", {
                "ExtendedSelectionTest.tetrahedralSalts",
                "ExtendedSelectionTest.alkeneSalts",
            }),
            ("extfunc-011", {
                "ExtendedSelectionTest.excludedSites",
                "ExtendedSelectionTest.multipleExcludedMatches",
                "ExtendedSelectionTest.excludedColors",
            }),
            ("wmf-001", {
                "WMFExportTest.highByteLabels",
                "WMFExportTest.fontNameBytes",
            }),
            ("wmf-003", {
                "WMFExportTest.signedVertices",
                "WMFExportTest.closedPath",
                "WMFExportTest.curvesAndContours",
            }),
            ("wmf-004", {
                "WMFExportTest.dashedStroke",
                "WMFExportTest.queryBridge",
            }),
            ("wmf-005", {
                "WMFExportTest.portraitMirror",
                "WMFExportTest.horizontalMirror",
                "WMFExportTest.verticalCrops",
            }),
            ("chirality-004", {
                "InversionRingTest.inversionPairs",
                "InversionRingTest.v2000ChiralFlag",
            }),
            ("mutator-002", {
                "MutatorTest.swap",
                "MutatorTest.swapStereo",
            }),
            ("mutator-003", {
                "MutatorTest.ringPositions",
                "MutatorTest.pyrrolidine",
                "MutatorTest.heterocycleOrder",
            }),
            ("mutator-005", {
                "MutatorTest.deletionBias",
                "MutatorTest.groupBias",
                "MutatorTest.oxygenBias",
            }),
            ("mutator-006", {
                "MutatorTest.uniformFrequencies",
                "MutatorTest.fiveAtomClosure",
                "MutatorTest.substitutedRingWeights",
            }),
            ("mutator-007", {
                "MutatorTest.neighborWeights",
                "MutatorTest.oxygenIndices",
            }),
            ("mutator-008", {
                "MutatorStereoTest.lostCenters",
                "MutatorStereoTest.alkeneConfiguration",
            }),
            ("mmffparam-001", {
                "MmffStaticPlaneTest.phenylSubstitutedCarbon",
                "MmffCsvTest.allPackagedTables",
                "MmffPanelTest.torsionAndOutOfPlaneVariants",
            }),
            ("mfun-002", {
                "MatrixFunctionsTest.negativePivot",
                "MatrixFunctionsTest.integerForms",
            }),
            ("mfun-003", {
                "MatrixFunctionsTest.nonpositiveMaximum",
                "MatrixFunctionsTest.signedRows",
            }),
            ("boron-001", {
                "MainGroupStereoTest.implicitHydride",
                "MainGroupStereoTest.hydrideDecoding",
                "MainGroupStereoTest.mappedBoronGeometry",
                "MainGroupStereoTest.chargeAndQueryState",
                "MainGroupStereoTest.isotopeAndAlkylTransfer",
                "MainGroupStereoTest.unspecifiedHydride",
                "MainGroupStereoTest.boratePrioritySweep",
            }),
            ("dative-001", {
                "DativeStereoTest.productArrow",
                "DativeStereoTest.productBranches",
            }),
            ("dative-002", {
                "DativeStereoTest.phosphorusExchange",
                "DativeStereoTest.allPhosphorusOrders",
            }),
            ("dative-003", {
                "DativeStereoTest.emitArrows",
                "DativeStereoTest.chelates",
                "DativeStereoTest.retainedHydrogen",
                "DativeStereoTest.donorGeometry",
            }),
            ("smiles-004", {
                "AromaticSmilesTest.reportedCycle",
                "AromaticSmilesTest.alternativeAssignments",
                "AromaticSmilesTest.reindexing",
                "AromaticSmilesTest.sixRing",
                "AromaticSmilesTest.fusedRings",
                "SmilesAuditTest.aromaticAndSalt",
            }),
            ("diastereo-001", {
                "DiastereotopicAtomTest.partialButane",
                "DiastereotopicAtomTest.sourceBonds",
                "DiastereotopicAtomTest.freshOrder",
            }),
            ("diastereo-002", {
                "DiastereotopicAtomTest.partialCounts",
                "DiastereotopicAtomTest.expandedCounts",
            }),
            ("hose-001", {
                "HoseCodeTest.copiedDrawing",
                "HoseCodeTest.deletion",
                "HoseCodeTest.freshAndGrowing",
            }),
            ("hose-002", {
                "HoseCodeTest.ethaneExpansion",
                "HoseCodeTest.oneExpandedEnd",
                "HoseCodeTest.expandedComparison",
            }),
            ("phesamath-003", {
                "ShapePoseTest.rotationAndAxisDerivative",
                "AcceptorGradientTest.planarControl",
                "AcceptorGradientTest.cartesianDifferences",
            }),
            ("docking-014", {
                "NativeRefinementTest.firstConformer",
                "NativeRefinementTest.lowerFourthConformer",
            }),
            ("mcsmap-001", {
                "MCSReactionMappingTest.defaultSearcher",
                "MCSReactionMappingTest.explicitHydrogen",
                "MCSReactionMappingTest.rejectedProduct",
                "MCSReactionMappingTest.queryState",
                "MCSReactionMappingTest.repeatedPair",
                "MCSReactionMappingTest.valence",
                "MCSReactionMappingTest.remapReordered",
                "MCSReactionMappingTest.chainRemapping",
                "MCSReactionMappingTest.clearVersusRetain",
                "MCSReactionMappingTest.retainedManualNumbers",
            }),
            ("interaction-008", {
                "InteractionIsotopesTest.labelledAcids",
                "InteractionIsotopesTest.protonatedEsters",
                "InteractionIsotopesTest.substitutionPanel",
                "InteractionIsotopesTest.donorMetadata",
                "InteractionIsotopesTest.radialContact",
            }),
            ("divergence-001", {
                "DivergenceTest.missingSupport",
                "DivergenceTest.asymmetricOrder",
                "DivergenceTest.smallDenominator",
            }),
            ("subflex-001", {
                "SubFlexophoreTest.reversedParent",
                "SubFlexophoreTest.repeatedType",
                "SubFlexophoreTest.explicitSwap",
                "FragmentDestinationTest.freshFragment",
                "FragmentDestinationTest.reusedFragment",
                "FragmentDestinationTest.unrelatedMapping",
            }),
            ("subflex-002", {
                "SubFlexophoreTest.hardFragment",
                "SubFlexophoreTest.hardMask",
            }),
            ("subflex-003", {
                "SubFlexophoreTest.duplicateHit",
                "SubFlexophoreTest.duplicateControlHit",
            }),
            ("alignmentshape-010", {
                "RigidOverlapTest.copyEvaluation",
                "RigidOverlapTest.copyBeforeEvaluation",
                "RigidOverlapTest.separatePoses",
            }),
            ("vizhelper-001", {
                "MolDistHistVizHelperTest.ordinaryHydrogen",
                "MolDistHistVizHelperTest.pointOnly",
                "MolDistHistVizHelperTest.attachedCopy",
                "MolDistHistVizHelperTest.emptyPoints",
            }),
            ("vizhelper-002", {
                "MolDistHistVizHelperTest.moleculeMerge",
                "MolDistHistVizHelperTest.pointOwnership",
                "MolDistHistVizHelperTest.mergeMode",
                "MolDistHistVizHelperTest.rejectingMerge",
            }),
            ("vizhelper-003", {
                "MolDistHistVizHelperTest.shiftedWeight",
                "MolDistHistVizHelperTest.displaySites",
                "MolDistHistVizHelperTest.hydrogenOrdering",
                "MolDistHistVizHelperTest.missingCategory",
            }),
            ("conformerset-003", {
                "ConformerSubsetTest.reflectedPrefix",
                "ConformerSubsetTest.orderAndEdits",
                "ConformerSubsetTest.interleavedPairs",
                "ConformerSubsetTest.orderedSubsets",
            }),
            ("mmffparam-002", {
                "MmffHydrazoneTest.hydrazones",
                "MmffHydrazoneTest.mappedChargeIncrements",
                "MmffHydrazoneTest.singleTorsion",
                "MmffHydrazoneTest.wholeMolecule",
            }),
            ("smiles-005", {
                "ReactionSmilesTest.bracketHydrogens",
                "ReactionSmilesTest.mappedAlleneReadBack",
            }),
            ("smiles-006", {
                "ReactionSmilesTest.reusedHand",
                "ReactionSmilesTest.longerProduct",
            }),
            ("smiles-007", {
                "ReactionSmilesTest.protonMap",
                "ReactionSmilesTest.mappedHydrogenStereo",
            }),
            ("structurecalc-008", {
                "StructureRotationTest.orientedBridge",
                "StructureRotationTest.obliqueRingSubstituent",
                "StructureRotationTest.handednessAndEncoding",
                "StructureRotationTest.explicitHydrogens",
            }),
            ("complexity-001", {
                "FragmentPeakTest.plateau",
                "FragmentPeakTest.uniform",
            }),
            ("smiles-008", {
                "AromaticHydrogenTest.benzene",
                "AromaticHydrogenTest.heterocycles",
                "AromaticHydrogenTest.fused",
                "AromaticHydrogenTest.mapped",
                "AromaticHydrogenTest.aromaticQuery",
            }),
            ("rotation-006", {
                "TorsionRelevanceTest.spectatorPermutations",
                "TorsionRelevanceTest.descriptorBoundary",
                "TorsionRelevanceTest.proposalAngles",
            }),
            ("inventor-001", {
                "MacrocycleGeometryTest.macrocycle",
                "MacrocycleGeometryTest.invention",
                "MacrocycleGeometryTest.independentSites",
                "MacrocycleGeometryTest.nearlyLinear",
            }),
            ("inventor-002", {
                "RingTemplateTest.closureStereo",
                "RingTemplateTest.winding",
                "RingTemplateTest.masks",
                "RingTemplateTest.fiveTrans",
            }),
            ("smiles-009", {
                "SmartsClosureTest.closingBond",
                "SmartsClosureTest.ringMembership",
                "SmartsClosureTest.combined",
                "SmartsClosureTest.reusedDigits",
            }),
            ("mmffparam-003", {
                "MmffAromaticResonanceTest.pairedTorsions",
                "MmffAromaticResonanceTest.fiveMemberedRings",
                "MmffAromaticResonanceTest.fixedGeometry",
                "MmffEmpiricalTorsionTest.aromaticClassControl",
            }),
            ("phesamath-004", {
                "BondDirectionGradientTest.unitDirection",
                "BondDirectionGradientTest.cartesianScores",
                "BondDirectionGradientTest.remappedCoordinates",
                "BondDirectionGradientTest.undefinedAndAligned",
            }),
            ("stereobond-004", {
                "HydrogenAxisRemovalTest.terminalWedge",
                "HydrogenAxisRemovalTest.freeOppositeEnd",
            }),
            ("phesamath-005", {
                "TerminalAcceptorGradientTest.nitrile",
                "TerminalAcceptorGradientTest.terminalGroups",
                "TerminalAcceptorGradientTest.coordinateOrder",
                "AcceptorGradientTest.otherBranches",
            }),
            ("smiles-010", {
                "SmartsListHydrogenTest.automatic",
                "SmartsGuessTest.amine",
                "SmartsGuessTest.symbolLists",
                "SmartsGuessTest.reaction",
            }),
            ("phesamath-006", {
                "AcceptorGradientTest.otherBranches",
                "AcceptorSumGradientTest.orthogonalArms",
                "AcceptorSumGradientTest.spatialScores",
                "AcceptorSumGradientTest.zeroLengthsAndCancellation",
                "AcceptorSumGradientTest.almostOpposite",
            }),
            ("smiles-011", {
                "SmartsHydrogenTest.attachedHydrogen",
                "SmartsListHydrogenTest.automatic",
            }),
            ("shape-002", {
                "ShapeTest.simplePointDecodeDiscrepancy",
                "PointContractTest.receptorRecords",
            }),
            ("ppoint-003", {
                "PharmacophoreVectorTest.aliphaticRotation",
                "PointContractTest.noOrientation",
            }),
            ("docking-001", {
                "DockRankingAuditTest.idoStateDiscrepancy",
                "DockPreparationTest.idoRefresh",
            }),
            ("shape-001", {
                "ShapeTest.emptyPointIdentityDiscrepancy",
                "CoordinateOverloadTest.defaultAlignment",
            }),
            ("selforganizer-004", {
                "DistanceRulesTest.contactSymmetry",
                "GenerationLimitTest.distanceProfile",
            }),
            ("alignmentshape-011", {
                "FlexibleFeatureTest.featureDerivative",
                "FlexibleFeatureTest.emptyFeatures",
                "FlexibleFeatureTest.featureRotation",
                "FlexibleFeatureTest.weightedCenters",
            }),
            ("stringfunctions-001", {
                "StringDelimiterTest.absentOpener",
                "StringDelimiterTest.shortBracketSequences",
                "StringDelimiterTest.tagBounds",
            }),
            ("mmp-011", {
                "MmpComplexityTest.chains",
                "MmpComplexityTest.bondOrders",
                "MmpComplexityTest.freshAlcohol",
                "MmpComplexityTest.smallGraphs",
                "MmpComplexityTest.symmetricGraphs",
            }),
            ("mmp-012", {
                "MmpPropertyStateTest.edited",
                "MmpPropertyStateTest.fresh",
            }),
            ("iocl-001", {
                "IOCLTest.borrowedInputs",
                "IOCLTest.streamBoundary",
                "IOCLTest.channelEncoding",
            }),
            ("subgraph-005", {
                "SubgraphPreparationTest.pentane",
                "SubgraphPreparationTest.edited",
                "SubgraphPreparationTest.explicitHydrogen",
                "SubgraphPreparationTest.rings",
            }),
            ("editorundo-001", {
                "EditorUndoTest.paste",
                "EditorUndoTest.template",
                "EditorUndoTest.open",
                "EditorUndoTest.clear",
                "EditorUndoTest.publicReplacement",
                "EditorUndoTest.halogens",
                "EditorUndoTest.rings",
            }),
            ("editorstereo-001", {
                "EditorStereoTest.enantiomers",
                "EditorStereoTest.reaction",
                "EditorStereoTest.explicitHydrogen",
                "EditorStereoTest.hydrogenOrder",
                "EditorStereoTest.queryHydrogenPolicy",
            }),
            ("smiledata-001", {
                "AttributeDataTest.namedValues",
                "AttributeDataTest.predictionOrder",
                "AttributeDataTest.summaryRows",
            }),
            ("nativemdl-001", {
                "NativeReaderTest.variationOrder",
                "NativeReaderTest.reactionPartners",
                "NativeReaderTest.importedParity",
            }),
            ("chemistryview-001", {
                "ChemistryClipboardTest.merge",
                "ChemistryClipboardTest.componentOrder",
            }),
            ("chemistryview-002", {
                "ChemistryViewStateTest.disabledBeforeLoad",
                "ChemistryViewStateTest.detached",
                "ChemistryViewStateTest.range",
                "ChemistryPopupTest.beforeContent",
            }),
            ("structureview-001", {
                "StructureViewTest.coordinates",
                "StructureViewTest.clear",
                "StructureViewTest.staleSelection",
            }),
            ("cdx-015", {
                "DrawingSyntaxTest.attributeText",
                "DrawingSyntaxTest.attributeFidelity",
                "DrawingSyntaxTest.textBoundary",
            }),
            ("rigidfragment-005", {
                "FragmentCancellationTest.emptyPool",
                "FragmentCancellationTest.throughGenerator",
            }),
            ("colorhelper-001", {
                "BrightnessTest.blackTargets",
                "BrightnessTest.brighterBounds",
                "BrightnessTest.lasso",
            }),
            ("formatter-001", {
                "CommandFormatTest.localeSelection",
                "CommandFormatTest.datePrecision",
            }),
            ("highlightmix-001", {
                "HighlightMixTest.overlap",
                "HighlightMixTest.ignoredMask",
                "HighlightMixTest.translucentLabel",
                "HighlightMixTest.zeroRadius",
            }),
            ("pipeline-001", {
                "PipeDeliveryTest.completion",
                "PipeDeliveryTest.interrupted",
                "PipeDeliveryTest.lastItem",
            }),
            ("customatom-001", {
                "CustomAtomInputTest.negativeMass",
                "CustomAtomInputTest.invalidHydrogen",
            }),
            ("pruningbar-001", {
                "PruningRangeTest.thumbEdge",
                "PruningRangeTest.disabledAfterDrag",
            }),
            ("tablemodel-001", {
                "SparseSupportTest.tableOutput",
                "SparseSupportTest.rename",
            }),
            ("torsion-005", {
                "TorsionResourceTest.brokenRow",
                "TorsionResourceTest.binsSurvive",
            }),
            ("regparams-001", {
                "RegressionSettingsTest.persistence",
                "LatentScoreTest.settings",
            }),
            ("surfacearea-001", {
                "BoronSurfaceTest.isotopes",
                "BoronSurfaceTest.polarFraction",
                "BoronSurfaceTest.unsupportedTypes",
            }),
            ("enumeration-004", {
                "DependentCentersTest.symmetric",
                "DependentCentersTest.extended",
                "BranchedCentersTest.pairedArms",
            }),
            ("modelxy-001", {
                "ModelRowIdentityTest.nestedSelection",
                "ModelRowIdentityTest.optionalMetadata",
                "ModelRowIdentityTest.partialTarget",
                "ModelRowIdentityTest.prediction",
                "ModelRowIdentityTest.sharedRows",
                "ModelRowIdentityTest.sorted",
                "ModelRowIdentityTest.splits",
                "ModelRowIdentityTest.targets",
            }),
            ("clipboard-002", {
                "ClipboardBlockTest.encodedLengths",
                "ClipboardBlockTest.classicAdapter",
                "ClipboardBlockTest.largeReaction",
                "ClipboardBlockTest.lengthLimit",
            }),
            ("clipboard-001", {
                "ReactionTextTest.embeddedCode",
                "ReactionTextTest.plainSmiles",
            }),
            ("dnd-001", {
                "ChemicalTransferTest.rejectedMolfile",
                "ChemicalTransferTest.moleculeFlavors",
                "ChemicalTransferTest.reactionSmiles",
                "ChemicalTransferTest.v3000Query",
            }),
            ("compoundcollection-001", {
                "CompoundExportTest.compactDwar",
                "CompoundBatchTest.pasteOrder",
                "CompoundBatchTest.updateRanges",
            }),
            ("substructure-004", {
                "BondRingRangeTest.middleRange",
                "BondRingRangeTest.indexedBoundary",
            }),
            ("queryeditor-001", {
                "QueryEditorTest.electronegativeRanges",
                "QueryEditorTest.disabledRingSize",
                "QueryEditorTest.halogens",
                "QueryEditorTest.highestOxidation",
            }),
            ("substructure-005", {
                "FragmentOxidationTest.storedTargets",
                "FragmentOxidationTest.indexed",
            }),
            ("queryeditor-002", {
                "ExcludedNeighbourTest.omittedFluorine",
                "ExcludedNeighbourTest.mixedNeighbours",
                "ExcludedNeighbourTest.multipleSelection",
            }),
            ("syncreator-001", {
                "ChemicalSpaceTest.roleContributions",
                "SplitLibraryTest.oxygenInsertion",
            }),
            ("wmf-007", {
                "WMFCommandsTest.copiedLabels",
                "WMFCommandsTest.copiedClip",
                "WMFCommandsTest.nestedCopies",
            }),
            ("verticalflow-001", {
                "VerticalPanelTest.browseStrip",
                "VerticalPanelTest.alignment",
                "VerticalPanelTest.resize",
            }),
            ("bondvector-002", {
                "BondSelectionHydrogenTest.plainHydrogen",
                "BondSelectionHydrogenTest.worker",
                "BondSelectionHydrogenTest.threonine",
            }),
            ("molecule3d-001", {
                "Molecule3dClearTest.clearAndExtract",
                "Molecule3dReuseTest.plainSource",
                "Molecule3dReuseTest.directAddAndTypedCopy",
            }),
            ("molfile-006", {
                "MolfileListIdentityTest.singletonLists",
                "MolfileListIdentityTest.labelledOxygen",
                "MolfileListIdentityTest.multipleElements",
            }),
            ("markush-003", {
                "MarkushEnumerationTest.queryChoice",
                "MarkushQuerySelectionTest.terminalHeteroatom",
            }),
            ("smilecov-001", {
                "MatrixLocationTest.translatedColumns",
                "VectorResidualTest.translatedCrossProducts",
                "VectorResidualTest.integerResiduals",
                "VectorResidualTest.translatedPearson",
            }),
            ("hidden-006", {
                "VisibilityDestinationTest.grow",
                "VisibilityDestinationTest.replace",
                "VisibilityDestinationTest.transfer",
            }),
            ("smiles-013", {
                "RecursiveHydrogenTest.ringAmine",
                "RecursiveHydrogenTest.nestedCounts",
            }),
            ("reaction-016", {
                "ClassifierRemapTest.incompleteFragment",
                "ClassifierRemapTest.oldCapacity",
                "ClassifierRemapTest.exhaustedCapacity",
            }),
            ("cdx-002", {
                "CdxExportTest.atomFields",
                "CdxExportTest.stereoNodeFields",
            }),
            ("editorstate-002", {
                "EditorPendingTest.pendingClear",
                "EditorPendingTest.pendingFragments",
            }),
            ("sar-001", {
                "ScaffoldPartitionTest.externalPiBonds",
                "ScaffoldPartitionTest.distinctSites",
                "ScaffoldPartitionTest.siteOrderPartition",
            }),
            ("moledit-004", {
                "AtomListValenceTest.inclusionLists",
                "AtomListValenceTest.candidateCharge",
                "AtomListValenceTest.nextValence",
            }),
            ("canonical-007", {
                "MixedAxisIdentityTest.sharedGroup",
                "MixedAxisIdentityTest.mixedAllene",
                "MixedAxisIdentityTest.threeSites",
                "MixedAxisIdentityTest.copyAndDecode",
                "BondAxisIdentityTest.singleAxis",
                "BondAxisIdentityTest.jointAndIndependent",
                "BondAxisIdentityTest.orGroup",
            }),
            ("racemate-001", {"RacemateStateTest.warmRequest", "RacemateStateTest.relativeGroups"}),
            ("molfile-003", {"ReactionAlleneTest.groupRoundTrip", "ReactionAlleneTest.eitherOwner",
                             "ReactionAlleneTest.explicitGroupNumber"}),
            ("bitarray-001", {"FragmentBitArrayTest.sizeTransitions",
                               "FragmentBitArrayTest.generatedPairs"}),
        ):
            expected = candidate.expected_outcomes([finding])
            self.assertEqual(cases, {k for k, v in expected.items() if v != "pass"})
            for key in cases:
                with self.assertRaises(ValueError):
                    candidate.compare_tests(expected, {**expected, key: "pass"})

    def test_atom_list_and_hydrogen_failure_order(self):
        key = "SmartsListHydrogenTest.automatic"
        undetected = "org.opentest4j.AssertionFailedError examples:24"
        later = "org.opentest4j.AssertionFailedError examples:25"
        for remaining, failure in (
            ([], "pass"),
            (["smiles-010"], undetected),
            (["smiles-011"], later),
            (["smiles-011", "smiles-010"], undetected),
        ):
            with self.subTest(remaining=remaining):
                expected = candidate.expected_outcomes(remaining)
                self.assertEqual(failure, expected[key])
                for incorrect in {undetected, later, "pass"} - {failure}:
                    with self.assertRaises(ValueError):
                        candidate.compare_tests(expected, {**expected, key: incorrect})

    def test_rotation_and_cartesian_failure_order(self):
        key = "ShapePoseTest.rotationAndAxisDerivative"
        axis = "org.opentest4j.AssertionFailedError identity:47"
        later = "org.opentest4j.AssertionFailedError rotationAndAxisDerivative:155"
        for remaining, failure in (
            ([], "pass"),
            (["phesamath-001"], axis),
            (["phesamath-003"], later),
            (["phesamath-003", "phesamath-001"], axis),
        ):
            with self.subTest(remaining=remaining):
                expected = candidate.expected_outcomes(remaining)
                self.assertEqual(failure, expected[key])
                for incorrect in {axis, later, "pass"} - {failure}:
                    with self.assertRaises(ValueError):
                        candidate.compare_tests(expected, {**expected, key: incorrect})

    def test_terminal_and_multi_neighbour_failure_order(self):
        key = "AcceptorGradientTest.otherBranches"
        terminal = "org.opentest4j.AssertionFailedError otherBranches:81"
        later = "org.opentest4j.AssertionFailedError otherBranches:78"
        for remaining, failure in (
            ([], "pass"),
            (["phesamath-005"], terminal),
            (["phesamath-006"], later),
            (["phesamath-006", "phesamath-005"], terminal),
        ):
            with self.subTest(remaining=remaining):
                expected = candidate.expected_outcomes(remaining)
                self.assertEqual(failure, expected[key])
                for incorrect in {terminal, later, "pass"} - {failure}:
                    with self.assertRaises(ValueError):
                        candidate.compare_tests(expected, {**expected, key: incorrect})

    def test_rotation_and_cartesian_failure_order(self):
        key = "ShapePoseTest.rotationAndAxisDerivative"
        axis = "org.opentest4j.AssertionFailedError identity:47"
        later = "org.opentest4j.AssertionFailedError rotationAndAxisDerivative:155"
        for remaining, failure in (
            ([], "pass"),
            (["phesamath-001"], axis),
            (["phesamath-003"], later),
            (["phesamath-003", "phesamath-001"], axis),
        ):
            with self.subTest(remaining=remaining):
                expected = candidate.expected_outcomes(remaining)
                self.assertEqual(failure, expected[key])
                for incorrect in {axis, later, "pass"} - {failure}:
                    with self.assertRaises(ValueError):
                        candidate.compare_tests(expected, {**expected, key: incorrect})

    def test_single_failure(self):
        item = read(challenge.folder / "open.json")[0]
        test, control = item["test"], item["control"]
        failure = read(challenge.folder / "observations.json")[test]
        expected = candidate.expected_outcomes([item["id"]])
        self.assertEqual({test: failure}, {k: v for k, v in expected.items() if v != "pass"})
        candidate.compare_tests(expected, expected.copy())
        missing = expected.copy()
        del missing[control]
        for actual in (
            missing,
            dict(expected, extra="pass"),
            {**expected, test: "pass"},
            {**expected, test: failure + "0"},
            {**expected, control: failure},
        ):
            with self.assertRaises(ValueError):
                candidate.compare_tests(expected, actual)


if __name__ == "__main__":
    unittest.main()
