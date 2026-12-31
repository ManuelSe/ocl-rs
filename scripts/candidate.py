"""Compare a separately built OpenChemLib checkout without updating the pin."""

import argparse
import os
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import challenge
import checks
import states
from common import (
    Path, dump, jar, java, loads, lock, output, pilot, read, require, run, sha,
)


def identity(checkout, library):
    def git(*args):
        return output("git", "-C", checkout, *args)

    require(Path(git("rev-parse", "--show-toplevel")) == checkout, "checkout root")
    require(not git("status", "--porcelain"), "dirty candidate checkout")
    with ZipFile(library) as archive:
        props = archive.read(
            "META-INF/maven/com.actelion.research/openchemlib/pom.properties"
        ).decode().splitlines()
    versions = [v.split("=", 1)[1] for v in props if v.startswith("version=")]
    require(len(versions) == 1, "ambiguous candidate version")
    version = versions[0]
    require(library.name == "openchemlib-" + version + ".jar", "candidate filename")
    return dict(version=version, sha=git("rev-parse", "HEAD"))


def compare_graphs(library, reference, scratch):
    # The runner normally reports the pin in every envelope. Build an isolated
    # copy with the checkout identity. The pin-specific schema remains intact.
    source = (pilot / "src/main/java/Runner.java").read_text()
    for key in ("version", "sha"):
        literal = '"' + lock[key] + '"'
        require(source.count(literal) == 1, "ambiguous runner identity")
        source = source.replace(literal, dump(reference[key]))
    runner = scratch / "Runner.java"
    runner.write_text(source)
    command = java("Runner")
    i = command.index("-cp") + 1
    deps = command[i].split(os.pathsep)
    require(Path(deps[1]).resolve() == jar.resolve(), "unexpected classpath")
    command[i] = os.pathsep.join([str(scratch), str(library), deps[0], *deps[2:]])
    run(
        "javac", "-proc:none", "-cp", command[i], "-d", scratch, runner,
        pilot / "src/main/java/StateTrace.java", timeout=60,
    )
    rows = [case["request"] for case in read(checks.spec)]
    expected = read(checks.baseline)
    checks.validate(rows, expected)
    # Compare the serialized results, changing only the expected build label.
    # Version and nested batch operations would require separate handling.
    for row in expected:
        require(row["op"] in {"inspect", "decode", "idcode"}, "pilot op")
    payload = "".join(dump(row) + "\n" for row in rows)
    raw = output(*command, input=payload, timeout=60)
    results = [loads(line) for line in raw.splitlines()]
    checks.science(results, read(checks.facts))
    for a, b in zip(expected, results, strict=True):
        require(dump(dict(a, reference=reference)) == dump(b), "pilot drift " + a["id"])
    print(len(results), "pilot observations matched")
    command[-1] = "StateTrace"
    states.capture(scratch, command)

    def traces(p):
        return [loads(line) for line in p.read_text().splitlines()]

    states.compare(traces(states.baseline), traces(scratch / "states.jsonl"))


# The pin passes these regressions. Require the observed failure site only
# when requested explicitly for a checkout on which it was reproduced.
comparison_revisions = frozenset({
    "fca222ead6ce1ecb0e0c419c4e0e546bb68f46c9",
    "4a80692d978b4b6fa38967e702209d8f57c986aa",
})
post_pin = {
    "srsearch-004": ({
        "SubreactionTest.productMode": "org.opentest4j.AssertionFailedError check:45",
    }, comparison_revisions),
    "cip-003": ({
        "ExplicitHydrogenCipTest.explicitDeuterium": "org.opentest4j.AssertionFailedError mirrorPair:35",
        "ExplicitHydrogenCipTest.tritium": "org.opentest4j.AssertionFailedError mirrorPair:35",
        "ExplicitHydrogenCipTest.otherCentres": "org.opentest4j.AssertionFailedError mirrorPair:35",
        "ExplicitHydrogenCipTest.geometricOrder": "org.opentest4j.AssertionFailedError geometricOrder:115",
    }, comparison_revisions),
}


def expected_outcomes(outstanding, revision=None):
    issues = {item["id"]: item["test"] for item in read(challenge.folder / "open.json")}
    known = read(challenge.folder / "observations.json")
    names = challenge.methods() - {"PilotTest.origin"}
    require(len(set(outstanding)) == len(outstanding), "duplicate finding")
    require(set(outstanding) <= issues.keys() | post_pin.keys(), "unknown finding")
    failures = {issues[name] for name in outstanding if name in issues}
    for finding, (cases, revisions) in post_pin.items():
        require(finding not in issues and cases and cases.keys() <= names - known.keys(),
                "post-pin cases must pass on pin")
        if finding in outstanding:
            require(revision in revisions, "unverified post-pin revision")
            failures.update(cases)
            known.update(cases)
    if "docking-012" in outstanding:
        failures.update({
            "MetalCoordinationTest.tiltedRamp",
            "MetalCoordinationTest.equatorialFirst",
            "MetalCoordinationTest.equatorialPlane",
        })
    if "docking-013" in outstanding:
        failures.update({
            "DockingStrainTest.reportOrder",
        })
    if "conformerset-002" in outstanding:
        failures.update({
            "ConformerIndexTest.separatedTorsions",
            "ConformerIndexTest.atomAndBondOrder",
            "ConformerIndexTest.largestFragment",
        })
    if "statistics-001" in outstanding:
        failures.update({
            "SummaryStatisticsTest.tinyValues",
        })
    if "doublearray-002" in outstanding:
        failures.update({
            "SummaryStatisticsTest.appendAfterSummary",
        })
    if "extfunc-010" in outstanding:
        failures.update({
            "ExtendedSelectionTest.alkeneSalts",
        })
    if "extfunc-011" in outstanding:
        failures.update({
            "ExtendedSelectionTest.multipleExcludedMatches",
            "ExtendedSelectionTest.excludedColors",
        })
    if "wmf-001" in outstanding:
        failures.update({
            "WMFExportTest.fontNameBytes",
        })
    if "wmf-003" in outstanding:
        failures.update({
            "WMFExportTest.closedPath",
            "WMFExportTest.curvesAndContours",
        })
    if "wmf-004" in outstanding:
        failures.update({
            "WMFExportTest.queryBridge",
        })
    if "wmf-005" in outstanding:
        failures.update({
            "WMFExportTest.horizontalMirror",
            "WMFExportTest.verticalCrops",
        })
    if "chirality-004" in outstanding:
        failures.update({
            "InversionRingTest.v2000ChiralFlag",
        })
    if "mutator-002" in outstanding:
        failures.update({
            "MutatorTest.swapStereo",
        })
    if "mutator-003" in outstanding:
        failures.update({
            "MutatorTest.pyrrolidine",
            "MutatorTest.heterocycleOrder",
        })
    if "mutator-005" in outstanding:
        failures.update({
            "MutatorTest.groupBias",
            "MutatorTest.oxygenBias",
        })
    if "mutator-006" in outstanding:
        failures.update({
            "MutatorTest.fiveAtomClosure",
            "MutatorTest.substitutedRingWeights",
        })
    if "mutator-007" in outstanding:
        failures.update({
            "MutatorTest.oxygenIndices",
        })
    if "mutator-008" in outstanding:
        failures.update({
            "MutatorStereoTest.alkeneConfiguration",
        })
    if "mmffparam-001" in outstanding:
        failures.update({
            "MmffCsvTest.allPackagedTables",
            "MmffPanelTest.torsionAndOutOfPlaneVariants",
            "MmffPlaneAtlasTest.fusedCarbon",
        })
    if "mfun-002" in outstanding:
        failures.update({
            "MatrixFunctionsTest.integerForms",
        })
    if "mfun-003" in outstanding:
        failures.update({
            "MatrixFunctionsTest.signedRows",
        })
    if "boron-001" in outstanding:
        failures.update({
            "MainGroupStereoTest.hydrideDecoding",
            "MainGroupStereoTest.mappedBoronGeometry",
            "MainGroupStereoTest.chargeAndQueryState",
            "MainGroupStereoTest.isotopeAndAlkylTransfer",
            "MainGroupStereoTest.unspecifiedHydride",
            "MainGroupStereoTest.boratePrioritySweep",
        })
    if "dative-001" in outstanding:
        failures.update({
            "DativeStereoTest.productBranches",
        })
    if "dative-002" in outstanding:
        failures.update({
            "DativeStereoTest.allPhosphorusOrders",
        })
    if "dative-003" in outstanding:
        failures.update({
            "DativeStereoTest.chelates",
            "DativeStereoTest.retainedHydrogen",
            "DativeStereoTest.donorGeometry",
        })
    if "smiles-004" in outstanding:
        failures.update({
            "AromaticSmilesTest.alternativeAssignments",
            "AromaticSmilesTest.reindexing",
            "AromaticSmilesTest.sixRing",
            "AromaticSmilesTest.fusedRings",
            "SmilesAuditTest.aromaticAndSalt",
        })
    if "diastereo-001" in outstanding:
        failures.update({
            "DiastereotopicAtomTest.sourceBonds",
            "DiastereotopicAtomTest.freshOrder",
        })
    if "diastereo-002" in outstanding:
        failures.update({
            "DiastereotopicAtomTest.expandedCounts",
        })
    if "hose-001" in outstanding:
        failures.update({
            "HoseCodeTest.deletion",
            "HoseCodeTest.freshAndGrowing",
        })
    if "hose-002" in outstanding:
        failures.update({
            "HoseCodeTest.oneExpandedEnd",
            "HoseCodeTest.expandedComparison",
        })
    if "phesamath-003" in outstanding:
        failures.update({
            "AcceptorGradientTest.cartesianDifferences",
        })
    if "docking-014" in outstanding:
        failures.update({
            "NativeRefinementTest.lowerFourthConformer",
        })
    if "mcsmap-001" in outstanding:
        failures.update({
            "MCSReactionMappingTest.explicitHydrogen",
            "MCSReactionMappingTest.rejectedProduct",
            "MCSReactionMappingTest.queryState",
            "MCSReactionMappingTest.repeatedPair",
            "MCSReactionMappingTest.valence",
            "MCSReactionMappingTest.remapReordered",
            "MCSReactionMappingTest.chainRemapping",
            "MCSReactionMappingTest.clearVersusRetain",
            "MCSReactionMappingTest.retainedManualNumbers",
        })
    if "interaction-008" in outstanding:
        failures.update({
            "InteractionIsotopesTest.protonatedEsters",
            "InteractionIsotopesTest.substitutionPanel",
            "InteractionIsotopesTest.donorMetadata",
            "InteractionIsotopesTest.radialContact",
        })
    if "divergence-001" in outstanding:
        failures.update({
            "DivergenceTest.asymmetricOrder",
            "DivergenceTest.smallDenominator",
        })
    if "subflex-001" in outstanding:
        failures.update({
            "SubFlexophoreTest.repeatedType",
            "SubFlexophoreTest.explicitSwap",
            "FragmentDestinationTest.freshFragment",
            "FragmentDestinationTest.reusedFragment",
            "FragmentDestinationTest.unrelatedMapping",
        })
    if "subflex-002" in outstanding:
        failures.update({
            "SubFlexophoreTest.hardMask",
        })
    if "subflex-003" in outstanding:
        failures.update({
            "SubFlexophoreTest.duplicateControlHit",
        })
    if "alignmentshape-010" in outstanding:
        failures.update({
            "RigidOverlapTest.copyBeforeEvaluation",
            "RigidOverlapTest.separatePoses",
        })
    if "vizhelper-001" in outstanding:
        failures.update({
            "MolDistHistVizHelperTest.pointOnly",
            "MolDistHistVizHelperTest.attachedCopy",
            "MolDistHistVizHelperTest.emptyPoints",
        })
    if "vizhelper-002" in outstanding:
        failures.update({
            "MolDistHistVizHelperTest.pointOwnership",
            "MolDistHistVizHelperTest.mergeMode",
            "MolDistHistVizHelperTest.rejectingMerge",
        })
    if "vizhelper-003" in outstanding:
        failures.update({
            "MolDistHistVizHelperTest.displaySites",
            "MolDistHistVizHelperTest.hydrogenOrdering",
            "MolDistHistVizHelperTest.missingCategory",
        })
    if "conformerset-003" in outstanding:
        failures.update({
            "ConformerSubsetTest.orderAndEdits",
            "ConformerSubsetTest.interleavedPairs",
            "ConformerSubsetTest.orderedSubsets",
        })
    if "mmffparam-002" in outstanding:
        failures.update({
            "MmffHydrazoneTest.mappedChargeIncrements",
            "MmffHydrazoneTest.singleTorsion",
            "MmffHydrazoneTest.wholeMolecule",
        })
    if "smiles-005" in outstanding:
        failures.update({
            "ReactionSmilesTest.mappedAlleneReadBack",
        })
    if "smiles-006" in outstanding:
        failures.update({
            "ReactionSmilesTest.longerProduct",
        })
    if "smiles-007" in outstanding:
        failures.update({
            "ReactionSmilesTest.mappedHydrogenStereo",
        })
    if "structurecalc-008" in outstanding:
        failures.update({
            "StructureRotationTest.obliqueRingSubstituent",
            "StructureRotationTest.handednessAndEncoding",
            "StructureRotationTest.explicitHydrogens",
        })
    if "complexity-001" in outstanding:
        failures.update({
            "FragmentPeakTest.uniform",
        })
    if "smiles-008" in outstanding:
        failures.update({
            "AromaticHydrogenTest.heterocycles",
            "AromaticHydrogenTest.fused",
            "AromaticHydrogenTest.mapped",
            "AromaticHydrogenTest.aromaticQuery",
        })
    if "rotation-006" in outstanding:
        failures.update({
            "TorsionRelevanceTest.descriptorBoundary",
            "TorsionRelevanceTest.proposalAngles",
        })
    if "inventor-001" in outstanding:
        failures.update({
            "MacrocycleGeometryTest.invention",
            "MacrocycleGeometryTest.independentSites",
            "MacrocycleGeometryTest.nearlyLinear",
        })
    if "inventor-002" in outstanding:
        failures.update({
            "RingTemplateTest.winding",
            "RingTemplateTest.masks",
            "RingTemplateTest.fiveTrans",
        })
    if "smiles-009" in outstanding:
        failures.update({
            "SmartsClosureTest.ringMembership",
            "SmartsClosureTest.combined",
            "SmartsClosureTest.reusedDigits",
        })
    if "mmffparam-003" in outstanding:
        failures.update({
            "MmffAromaticResonanceTest.fiveMemberedRings",
            "MmffAromaticResonanceTest.fixedGeometry",
            "MmffEmpiricalTorsionTest.aromaticClassControl",
        })
    if "phesamath-004" in outstanding:
        failures.update({
            "BondDirectionGradientTest.cartesianScores",
            "BondDirectionGradientTest.remappedCoordinates",
            "BondDirectionGradientTest.undefinedAndAligned",
        })
    if "stereobond-004" in outstanding:
        failures.update({
            "HydrogenAxisRemovalTest.freeOppositeEnd",
        })
    if "phesamath-005" in outstanding:
        failures.update({
            "TerminalAcceptorGradientTest.terminalGroups",
            "TerminalAcceptorGradientTest.coordinateOrder",
            "AcceptorGradientTest.otherBranches",
        })
    if "smiles-010" in outstanding:
        failures.update({
            "SmartsGuessTest.symbolLists",
            "SmartsGuessTest.reaction",
        })
    if "phesamath-006" in outstanding:
        failures.update({
            "AcceptorSumGradientTest.spatialScores",
            "AcceptorSumGradientTest.zeroLengthsAndCancellation",
            "AcceptorSumGradientTest.almostOpposite",
        })
    if "shape-002" in outstanding:
        failures.update({
            "PointContractTest.receptorRecords",
        })
    if "ppoint-003" in outstanding:
        failures.update({
            "PointContractTest.noOrientation",
        })
    if "docking-001" in outstanding:
        failures.update({
            "DockPreparationTest.idoRefresh",
        })
    if "shape-001" in outstanding:
        failures.update({
            "CoordinateOverloadTest.defaultAlignment",
        })
    if "selforganizer-004" in outstanding:
        failures.update({
            "GenerationLimitTest.distanceProfile",
        })
    if "alignmentshape-011" in outstanding:
        failures.update({
            "FlexibleFeatureTest.emptyFeatures",
            "FlexibleFeatureTest.featureRotation",
            "FlexibleFeatureTest.weightedCenters",
        })
    if "stringfunctions-001" in outstanding:
        failures.update({
            "StringDelimiterTest.shortBracketSequences",
            "StringDelimiterTest.tagBounds",
        })
    if "mmp-011" in outstanding:
        failures.update({
            "MmpComplexityTest.bondOrders",
            "MmpComplexityTest.freshAlcohol",
            "MmpComplexityTest.smallGraphs",
            "MmpComplexityTest.symmetricGraphs",
        })
    if "mmp-012" in outstanding:
        failures.update({
            "MmpPropertyStateTest.fresh",
        })
    if "iocl-001" in outstanding:
        failures.update({
            "IOCLTest.streamBoundary",
            "IOCLTest.channelEncoding",
        })
    if "subgraph-005" in outstanding:
        failures.update({
            "SubgraphPreparationTest.edited",
            "SubgraphPreparationTest.explicitHydrogen",
            "SubgraphPreparationTest.rings",
        })
    if "editorundo-001" in outstanding:
        failures.update({
            "EditorUndoTest.template",
            "EditorUndoTest.open",
            "EditorUndoTest.clear",
            "EditorUndoTest.publicReplacement",
            "EditorUndoTest.halogens",
            "EditorUndoTest.rings",
        })
    if "editorstereo-001" in outstanding:
        failures.update({
            "EditorStereoTest.reaction",
            "EditorStereoTest.explicitHydrogen",
            "EditorStereoTest.hydrogenOrder",
            "EditorStereoTest.queryHydrogenPolicy",
        })
    if "smiledata-001" in outstanding:
        failures.update({
            "AttributeDataTest.predictionOrder",
            "AttributeDataTest.summaryRows",
        })
    if "nativemdl-001" in outstanding:
        failures.update({
            "NativeReaderTest.reactionPartners",
            "NativeReaderTest.importedParity",
        })
    if "chemistryview-001" in outstanding:
        failures.update({
            "ChemistryClipboardTest.componentOrder",
        })
    if "chemistryview-002" in outstanding:
        failures.update({
            "ChemistryViewStateTest.detached",
            "ChemistryViewStateTest.range",
            "ChemistryPopupTest.beforeContent",
        })
    if "structureview-001" in outstanding:
        failures.update({
            "StructureViewTest.clear",
            "StructureViewTest.staleSelection",
        })
    if "cdx-015" in outstanding:
        failures.update({
            "DrawingSyntaxTest.attributeFidelity",
            "DrawingSyntaxTest.textBoundary",
        })
    if "rigidfragment-005" in outstanding:
        failures.update({
            "FragmentCancellationTest.throughGenerator",
        })
    if "colorhelper-001" in outstanding:
        failures.update({
            "BrightnessTest.brighterBounds",
            "BrightnessTest.lasso",
        })
    if "formatter-001" in outstanding:
        failures.update({
            "CommandFormatTest.datePrecision",
        })
    if "highlightmix-001" in outstanding:
        failures.update({
            "HighlightMixTest.ignoredMask",
            "HighlightMixTest.translucentLabel",
            "HighlightMixTest.zeroRadius",
        })
    if "pipeline-001" in outstanding:
        failures.update({
            "PipeDeliveryTest.interrupted",
            "PipeDeliveryTest.lastItem",
        })
    if "customatom-001" in outstanding:
        failures.update({
            "CustomAtomInputTest.invalidHydrogen",
        })
    if "pruningbar-001" in outstanding:
        failures.update({
            "PruningRangeTest.disabledAfterDrag",
        })
    if "tablemodel-001" in outstanding:
        failures.update({
            "SparseSupportTest.rename",
        })
    if "torsion-005" in outstanding:
        failures.update({
            "TorsionResourceTest.binsSurvive",
        })
    if "regparams-001" in outstanding:
        failures.update({
            "LatentScoreTest.settings",
        })
    if "surfacearea-001" in outstanding:
        failures.update({
            "BoronSurfaceTest.polarFraction",
            "BoronSurfaceTest.unsupportedTypes",
        })
    if "enumeration-004" in outstanding:
        failures.update({
            "DependentCentersTest.extended",
            "BranchedCentersTest.pairedArms",
        })
    if "modelxy-001" in outstanding:
        failures.update({
            "ModelRowIdentityTest.optionalMetadata",
            "ModelRowIdentityTest.partialTarget",
            "ModelRowIdentityTest.prediction",
            "ModelRowIdentityTest.sharedRows",
            "ModelRowIdentityTest.sorted",
            "ModelRowIdentityTest.splits",
            "ModelRowIdentityTest.targets",
        })
    if "clipboard-002" in outstanding:
        failures.update({
            "ClipboardBlockTest.classicAdapter",
            "ClipboardBlockTest.largeReaction",
            "ClipboardBlockTest.lengthLimit",
        })
    if "clipboard-001" in outstanding:
        failures.update({
            "ReactionTextTest.plainSmiles",
        })
    if "dnd-001" in outstanding:
        failures.update({
            "ChemicalTransferTest.moleculeFlavors",
            "ChemicalTransferTest.reactionSmiles",
            "ChemicalTransferTest.v3000Query",
        })
    if "compoundcollection-001" in outstanding:
        failures.update({
            "CompoundBatchTest.pasteOrder",
            "CompoundBatchTest.updateRanges",
        })
    if "substructure-004" in outstanding:
        failures.update({
            "BondRingRangeTest.indexedBoundary",
        })
    if "queryeditor-001" in outstanding:
        failures.update({
            "QueryEditorTest.disabledRingSize",
            "QueryEditorTest.halogens",
            "QueryEditorTest.highestOxidation",
        })
    if "substructure-005" in outstanding:
        failures.update({
            "FragmentOxidationTest.indexed",
        })
    if "queryeditor-002" in outstanding:
        failures.update({
            "ExcludedNeighbourTest.mixedNeighbours",
            "ExcludedNeighbourTest.multipleSelection",
        })
    if "syncreator-001" in outstanding:
        failures.update({
            "SplitLibraryTest.oxygenInsertion",
        })
    if "wmf-007" in outstanding:
        failures.update({
            "WMFCommandsTest.copiedClip",
            "WMFCommandsTest.nestedCopies",
        })
    if "verticalflow-001" in outstanding:
        failures.update({
            "VerticalPanelTest.alignment",
            "VerticalPanelTest.resize",
        })
    if "bondvector-002" in outstanding:
        failures.update({
            "BondSelectionHydrogenTest.worker",
            "BondSelectionHydrogenTest.threonine",
        })
    if "molecule3d-001" in outstanding:
        failures.update({
            "Molecule3dReuseTest.plainSource",
            "Molecule3dReuseTest.directAddAndTypedCopy",
        })
    if "molfile-006" in outstanding:
        failures.update({
            "MolfileListIdentityTest.labelledOxygen",
            "MolfileListIdentityTest.multipleElements",
        })
    if "markush-003" in outstanding:
        failures.update({
            "MarkushQuerySelectionTest.terminalHeteroatom",
        })
    if "smilecov-001" in outstanding:
        failures.update({
            "VectorResidualTest.translatedCrossProducts",
            "VectorResidualTest.integerResiduals",
            "VectorResidualTest.translatedPearson",
        })
    if "hidden-006" in outstanding:
        failures.update({
            "VisibilityDestinationTest.replace",
            "VisibilityDestinationTest.transfer",
        })
    if "smiles-013" in outstanding:
        failures.update({
            "RecursiveHydrogenTest.nestedCounts",
        })
    if "reaction-016" in outstanding:
        failures.update({
            "ClassifierRemapTest.oldCapacity",
            "ClassifierRemapTest.exhaustedCapacity",
        })
    if "cdx-002" in outstanding:
        failures.add("CdxExportTest.stereoNodeFields")
    if "editorstate-002" in outstanding:
        failures.update({
            "EditorPendingTest.pendingFragments",
        })
    if "sar-001" in outstanding:
        failures.update({"ScaffoldPartitionTest.distinctSites", "ScaffoldPartitionTest.siteOrderPartition"})
    if "moledit-004" in outstanding:
        failures.update({"AtomListValenceTest.candidateCharge", "AtomListValenceTest.nextValence"})
    if "canonical-010" in outstanding:
        failures.add("MesoAnchorTest.anchoredGroups")
    if "canonical-007" in outstanding:
        failures.update({
            "MixedAxisIdentityTest.mixedAllene",
            "MixedAxisIdentityTest.threeSites",
            "MixedAxisIdentityTest.copyAndDecode",
            "BondAxisIdentityTest.singleAxis",
            "BondAxisIdentityTest.jointAndIndependent",
            "BondAxisIdentityTest.orGroup",
            "BondAxisIdentityTest.repeatedComponentLimit",
        })
    if "racemate-001" in outstanding:
        failures.add("RacemateStateTest.relativeGroups")
    if "molfile-003" in outstanding:
        failures.update({"ReactionAlleneTest.eitherOwner", "ReactionAlleneTest.explicitGroupNumber"})
    if "bitarray-001" in outstanding:
        failures.add("FragmentBitArrayTest.generatedPairs")
    if "mcs-004" in outstanding:
        # The same pruning can drop a tied alternative while preserving size.
        failures.add("McsGrowthTest.equalMaxima")
    # These four cases independently assert the same positive count semantics.
    # Only this exact set accompanies io-006. Its paired control must still pass.
    if "io-006" in outstanding:
        failures.update({
            "MolSubstitutionAuditTest.doubleBondAndTwoConstraints",
            "MolSubstitutionAuditTest.isotopeRecordOrder",
            "MolSubstitutionAuditTest.neighbourKinds",
            "MolSubstitutionAuditTest.plainHydrogenAndSix",
        })
    # The axis check fails before the Cartesian derivative is reached.
    # A corrected rotation alone exposes the later error in the same test.
    if "phesamath-003" in outstanding and "phesamath-001" not in outstanding:
        shared = "ShapePoseTest.rotationAndAxisDerivative"
        require(known[shared] == "org.opentest4j.AssertionFailedError identity:47",
                "changed rotation failure")
        failures.add(shared)
        known[shared] = "org.opentest4j.AssertionFailedError rotationAndAxisDerivative:155"
    # With terminal acceptors fixed the next neighbour count fails instead.
    if "phesamath-006" in outstanding and "phesamath-005" not in outstanding:
        shared = "AcceptorGradientTest.otherBranches"
        require(known[shared] == "org.opentest4j.AssertionFailedError otherBranches:81",
                "changed terminal acceptor failure")
        failures.add(shared)
        known[shared] = "org.opentest4j.AssertionFailedError otherBranches:78"
    # A missed list masks the false positive from a skipped attached hydrogen.
    if "smiles-010" in outstanding or "smiles-011" in outstanding:
        shared = "SmartsListHydrogenTest.automatic"
        require(known[shared] == "org.opentest4j.AssertionFailedError examples:24",
                "changed list recognition failure")
        failures.add(shared)
        if "smiles-010" not in outstanding:
            known[shared] = "org.opentest4j.AssertionFailedError examples:25"
    require(failures <= names & known.keys(), "missing characterization")
    return {key: known[key] if key in failures else "pass" for key in names}


def compare_tests(expected, actual):
    missing = sorted(expected.keys() - actual.keys())
    extra = sorted(actual.keys() - expected.keys())
    changed = sorted(k for k in expected.keys() & actual.keys() if expected[k] != actual[k])
    require(
        not missing and not extra and not changed,
        f"candidate drift {missing=} {extra=} {changed=}",
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkout", type=Path, help="clean checkout after a fresh Maven build")
    parser.add_argument(
        "--outstanding", action="append", default=[], metavar="ID",
        help="require this focused regression to reproduce the exact recorded failure",
    )
    args = parser.parse_args()
    checkout = args.checkout.resolve()
    libraries = list((checkout / "target").glob("openchemlib-*.jar"))
    require(len(libraries) == 1, "expected one freshly built candidate JAR")
    library = libraries[0]
    require(library.resolve() != jar.resolve(), "candidate must be a separate build")
    reference = identity(checkout, library)
    before = sha(library)
    print(reference, before)
    expected = expected_outcomes(args.outstanding, reference["sha"])
    with TemporaryDirectory() as tmp:
        compare_graphs(library, reference, Path(tmp))
    compare_tests(expected, challenge.execute(library))
    require(identity(checkout, library) == reference and sha(library) == before, "candidate changed")
    print(len(expected), "portable outcomes matched. Required failures", sorted(args.outstanding))


if __name__ == "__main__":
    main()
