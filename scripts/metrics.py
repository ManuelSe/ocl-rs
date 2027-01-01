"""Collect executed JaCoCo lines and branches, distinct from source call sites."""

import urllib.request
import xml.etree.ElementTree as ET
from common import (
    Path,
    local,
    jar,
    read,
    require,
    sha,
    run,
    write,
    java,
    output,
    loads,
    pilot,
    lock,
)


def jacoco(name, kind, digest):
    file = Path(f".cache/org.jacoco.{name}-0.8.13-{kind}.jar")
    if not file.exists():
        urllib.request.urlretrieve(
            f"https://repo.maven.apache.org/maven2/org/jacoco/org.jacoco.{name}/0.8.13/{file.name}",
            file,
        )
    require(sha(file) == digest, "JaCoCo checksum " + name)
    return file.absolute()


execution = local / "jacoco.exec"


prefixes = (
    "com.actelion.research.",
    "org.openmolecules.",
    "org.machinelearning.",
    "smile.",
    "info.",
)


def includes(classes):
    for name in classes:
        require(name.startswith(prefixes), "uninstrumented class " + name)
    return ":".join(p + "*" for p in prefixes)


def instrument():
    import zipfile

    with zipfile.ZipFile(jar) as archive:
        selected = includes(
            name[:-6].replace("/", ".")
            for name in archive.namelist()
            if name.endswith(".class")
        )
    agent = jacoco(
        "agent",
        "runtime",
        "47e700ccb0fdb9e27c5241353f8161938f4e53c3561dd35e063c5fe88dc3349b",
    )
    execution.unlink(missing_ok=True)
    return f"-javaagent:{agent}=destfile={execution.absolute()},includes={selected}"


def render_coverage(probes, xml):
    import subprocess

    cli = jacoco(
        "cli",
        "nodeps",
        "8f748683833d4dc4d72cea5d6b43f49344687b831e0582c97bcb9b984e3de0a3",
    )
    try:
        run(
            "java", "-Xmx512m", "-XX:ActiveProcessorCount=2", "-jar", cli,
            "report", probes, "--classfiles", jar, "--xml", xml,
            timeout=90, capture_output=True,
        )
    except subprocess.SubprocessError as exc:
        raise ValueError("cannot render JaCoCo execution data") from exc


def report():
    xml = local / "jacoco.xml"
    render_coverage(execution, xml)
    summarize(xml, local)


def summarize(xml, folder):
    results = {}
    for c in ET.parse(xml).iter("class"):
        name = c.get("name").replace("/", ".")
        if name not in read_scope:
            continue
        counters = {}
        for counter in c.findall("counter"):
            key = counter.get("type")
            if key in ["LINE", "BRANCH", "METHOD"]:
                n = int(counter.get("covered"))
                counters[key] = [n, n + int(counter.get("missed"))]
        require(counters["LINE"][0] > 0, "no coverage " + name)
        results[name] = counters
    require(set(results) == read_scope, "missing class")
    write(
        folder / "metrics.json",
        dict(jar=sha(jar), pin=lock["sha"], jacoco="0.8.13", classes=results),
    )
    reach(xml, folder)


read_scope = {
    "com.actelion.research.chem." + n
    for n in "Molecule ExtendedMolecule StereoMolecule SmilesParser SmilesAtomParser Canonizer RingCollection IDCodeParser IDCodeParserWithoutCoordinateInvention MolfileCreator MolfileV3Creator MolfileParser io.SDFileParser SSSearcher reaction.Reaction reaction.ReactionEncoder descriptor.DescriptorHandlerLongFFP512 prediction.CLogPPredictor prediction.SolubilityPredictor conf.BondAngleSet forcefield.mmff.ForceFieldMMFF94 phesa.PheSAAlignment phesa.ShapeVolume docking.receptorpharmacophore.NegativeReceptorImage AbstractDepictor SVGDepictor Depictor2D docking.ScoringTask docking.scoring.plp.PLPTerm conf.SymmetryCorrectedRMSDCalculator".split()
}


read_scope.add("org.openmolecules.chem.conf.gen.ConformerGenerator")
read_scope.update(
    "com.actelion.research.chem." + name
    for name in "io.RXNFileParser io.RXNFileCreator io.RXNFileV3Creator io.RDFileParser conf.Conformer forcefield.mmff.table.Charge forcefield.mmff.Electrostatic".split()
)
read_scope.update(
    "org.openmolecules.chem.conf.gen." + name
    for name in ["TorsionSetStrategyRandom", "RotatableBond"]
)


read_scope.add("com.actelion.research.calc.Matrix")
read_scope.update(
    {
        "com.actelion.research.calc.LUDecomposition",
        "com.actelion.research.calc.SingularValueDecomposition",
    }
)
read_scope.update(
    "com.actelion.research.chem." + name
    for name in "forcefield.mmff.MMFFPositionConstraint forcefield.mmff.MMFFExternalPositionConstraint phesa.DescriptorHandlerShape".split()
)


read_scope.update(
    "com.actelion.research.chem." + name
    for name in "IsomericSmilesCreator descriptor.DescriptorHandlerIntVector descriptor.DescriptorEncoder descriptor.DescriptorHandlerLongCFP descriptor.DescriptorHandlerSkeletonSpheres descriptor.SimilarityCalculatorDoubleArray docking.scoring.ChemPLP docking.scoring.chemscore.HBTerm docking.scoring.chemscore.MetalTerm docking.scoring.chemscore.SimpleMetalTerm docking.scoring.idoscore.InteractionTerm docking.scoring.plp.REPTerm interactions.statistics.InteractionAtomTypeCalculator".split()
)


read_scope.update(
    "com.actelion.research.chem." + name
    for name in "alignment3d.KabschAlignment alignment3d.transformation.Quaternion alignment3d.transformation.TransformationSequence alignment3d.transformation.Rotation alignment3d.transformation.Translation prediction.PropertyCalculator prediction.MolecularPropertyHelper prediction.PolarSurfaceAreaPredictor prediction.TotalSurfaceAreaPredictor prediction.DrugScoreCalculator prediction.DruglikenessPredictor prediction.DruglikenessPredictorWithIndex prediction.GlobularityCalculator prediction.ParameterizedStringList io.pdb.calc.AminoAcids io.pdb.parser.AtomRecord io.pdb.parser.PDBFileEntry io.pdb.parser.PDBFileParser io.pdb.parser.ProteinSynthesizer io.pdb.parser.Residue io.pdb.parser.StructureAssembler".split()
)


read_scope.update(
    "com.actelion.research.chem." + name
    for name in "SSSearcherWithIndex Coordinates".split()
)


read_scope.update(
    "com.actelion.research.chem." + name
    for name in "MoleculeStandardizer MoleculeNeutralizer AtomFunctionAnalyzer docking.DockingUtils phesa.DescriptorHandlerShapeOneConf phesa.EvaluableOverlap phesaflex.EvaluableFlexibleOverlap phesaflex.FlexibleShapeAlignment alignment3d.PheSAAlignmentOptimizer".split()
)


read_scope.update(
    "com.actelion.research.chem." + name
    for name in "optimization.OptimizerLBFGS conf.BondRotationHelper".split()
)


read_scope.update(
    "com.actelion.research.chem." + name
    for name in "AtomTypeList AtomTypeCalculator".split()
)


read_scope.update(
    "com.actelion.research.chem." + name
    for name in "MolecularFormula IsotopeHelper".split()
)


read_scope.update(
    "com.actelion.research.chem.forcefield.mmff." + name
    for name in "Search VanDerWaals table.Torsion table.VanDerWaals table.Atom".split()
)


read_scope.update(
    "com.actelion.research.chem." + name
    for name in "alignment3d.transformation.Scaling alignment3d.transformation.Transformation".split()
)


read_scope.update(
    {
        "com.actelion.research.util.BitUtils",
        "com.actelion.research.util.datamodel.IntVec",
        "com.actelion.research.calc.VectorSimilarity",
    }
)


read_scope.update(
    "com.actelion.research.chem." + name
    for name in "descriptor.DescriptorHandlerFunctionalGroups".split()
)


read_scope.update(
    "com.actelion.research.chem.forcefield.mmff." + name
    for name in ("Electrostatic", "Separation", "SortedPair", "PeriodicTable")
)


read_scope.update(
    "com.actelion.research.chem." + name
    for name in "forcefield.AbstractForceField".split()
)


read_scope.add("com.actelion.research.chem.CanonizerBaseValue")


read_scope.update(
    "com.actelion.research.chem." + name
    for name in "descriptor.pharmacophoretree.FeatureCalculator descriptor.pharmacophoretree.IonizableGroupDetector2D phesa.pharmacophore.IonizableGroupDetector phesa.pharmacophore.pp.ChargePoint descriptor.pharmacophoretree.HungarianAlgorithm".split()
)


read_scope.update(
    "com.actelion.research.chem." + name
    for name in "docking.scoring.IdoScore docking.LigandPose potentialenergy.PositionConstraint forcefield.mmff.TorsionAngle forcefield.mmff.type.Torsion".split()
)


read_scope.update(
    "com.actelion.research.chem." + name
    for name in "CanonizerMesoHelper".split()
)


read_scope.update(
    "com.actelion.research.chem." + name
    for name in "conf.TorsionDB conf.TorsionDetail conf.TorsionDescriptorHelper conf.TorsionDescriptor conf.TorsionRelevanceHelper".split()
)


read_scope.update(
    "com.actelion.research.chem." + name
    for name in "mmp.MMPFragmenter mmp.MMPUniqueFragments".split()
)


read_scope.update(
    "com.actelion.research.chem." + name
    for name in "io.CompoundFileParser io.CompoundFileHelper io.DWARFileParser io.ODEFileParser mmp.MMPReader".split()
)


read_scope.update(
    "com.actelion.research.chem." + name
    for name in "forcefield.mmff.Vector3 docking.DockingEngine docking.DockingEngine$DockingResult".split()
)


read_scope.update(
    "com.actelion.research.chem.forcefield.mmff.table." + name
    for name in ("Def", "Dfsb", "Bndk", "CovRad", "HerschbachLaurie")
)


read_scope.update(
    "com.actelion.research.chem." + name
    for name in "conf.ConformerSet".split()
)


read_scope.update(
    {
        "com.actelion.research.calc.CorrelationCalculator",
        "com.actelion.research.calc.classification.PrecisionAndRecall",
        "com.actelion.research.chem.reaction.ReactionClassifier",
        "com.actelion.research.chem.reaction.Classification",
        "com.actelion.research.chem.optimization.MCHelper",
        "com.actelion.research.chem.optimization.Lnsrch",
        "com.actelion.research.chem.io.pdb.mmcif.MMCIFBlock",
        "com.actelion.research.chem.io.pdb.mmcif.MMCIFElement",
        "com.actelion.research.chem.io.pdb.mmcif.MMCIFParser",
        "com.actelion.research.chem.io.pdb.mmcif.MMCIFTable",
        "com.actelion.research.chem.AbstractDrawingObject",
        "com.actelion.research.chem.DrawingObjectFactory",
        "com.actelion.research.chem.DrawingObjectList",
        "com.actelion.research.chem.TextDrawingObject",
        "com.actelion.research.chem.reaction.ReactionArrow",
        "com.actelion.research.util.BinaryEncoder",
        "com.actelion.research.util.BinaryDecoder",
        "com.actelion.research.chem.potentialenergy.BondConstraint",
        "com.actelion.research.chem.potentialenergy.TorsionConstraint",
        "com.actelion.research.chem.potentialenergy.EmpiricalLigandStrain",
        "com.actelion.research.chem.conf.torsionstrain.StatisticalTorsionTerm",
        "com.actelion.research.chem.forcefield.mmff.Sdf",
        "com.actelion.research.chem.forcefield.mmff.Search",
        "com.actelion.research.chem.io.DWARFileCreator",
        "com.actelion.research.chem.reaction.ReactionIndexer",
        "com.actelion.research.chem.reaction.Transformer",
        "com.actelion.research.chem.reaction.TransformerRule",
        "com.actelion.research.chem.DepictorTransformation",
        "com.actelion.research.chem.ExtendedDepictor",
        "org.openmolecules.chem.interaction.rf.RFInteraction",
        "org.openmolecules.chem.interaction.rf.RFKnowledgeBase",
        "org.openmolecules.chem.interaction.rf.RFKnowledgeBase$RFDetail",
        "org.openmolecules.chem.interaction.rf.RFInteractionList",
        "org.openmolecules.chem.interaction.rf.InteractionGeometry",
        "com.actelion.research.chem.MarkushStructure",
        "com.actelion.research.chem.io.Mol2FileParser",
        "com.actelion.research.chem.io.AbstractParser",
        "com.actelion.research.chem.interactions.InteractionPoint",
        "com.actelion.research.chem.alignment3d.transformation.ExponentialMap",
        "com.actelion.research.chem.alignment3d.transformation.RotationDerivatives",
        "com.actelion.research.chem.SortedStringList",
        "com.actelion.research.chem.mcs.ExhaustiveFragmentGeneratorBonds",
        "com.actelion.research.chem.mcs.ExhaustiveFragmentGeneratorAtoms",
        "com.actelion.research.chem.properties.complexity.BitArray128",
        "com.actelion.research.chem.properties.complexity.BitArray128Factory",
        "com.actelion.research.chem.properties.complexity.FragmentDefinedByBondsIdCode",
        "org.openmolecules.chem.conf.gen.TorsionSet",
        "org.openmolecules.chem.conf.gen.TorsionSetStrategy",
        "org.openmolecules.chem.conf.gen.TorsionSetEncoder",
        "org.openmolecules.chem.conf.gen.TorsionSetEliminationRule",
        "org.openmolecules.chem.conf.gen.TorsionSetStrategyLikelySystematic",
        "org.openmolecules.chem.conf.gen.RigidFragment",
        "org.openmolecules.chem.conf.gen.ConformerSetDiagnostics",
        "com.actelion.research.chem.mcs.MCS",
        "com.actelion.research.chem.mcs.MCSFast",
        "com.actelion.research.chem.io.CDXParser",
        "com.actelion.research.chem.io.CDXMLParser",
        "com.actelion.research.chem.io.CDX2CDXML",
        "com.actelion.research.chem.descriptor.DescriptorHelper",
        "com.actelion.research.chem.descriptor.DescriptorHandlerStandardFactory",
        "com.actelion.research.chem.descriptor.DescriptorHandlerStandard2DFactory",
        "com.actelion.research.chem.phesaflex.MathHelper",
        "com.actelion.research.chem.phesa.PheSAAlignment$PheSAResult",
        "com.actelion.research.chem.phesa.EncodeFunctions",
        "com.actelion.research.chem.descriptor.flexophore.calculator.GeometryCalculator",
        "com.actelion.research.chem.io.pdb.calc.GeometryCalculator",
        "com.actelion.research.chem.io.pdb.calc.MoleculeGrid",
        "com.actelion.research.chem.contrib.HoseCodeCreator",
        "com.actelion.research.gui.clipboard.external.ChemDrawCDX",
        "com.actelion.research.chem.chemicalspaces.synthon.SynthonReactor",
        "com.actelion.research.chem.contrib.HydrogenHandler",
        "com.actelion.research.chem.contrib.DiastereotopicAtomID",
        "com.actelion.research.chem.descriptor.DescriptorHandlerBinarySkelSpheres",
        "com.actelion.research.chem.phesa.pharmacophore.PPTriangle",
        "com.actelion.research.chem.phesa.pharmacophore.PPTriangleCreator",
        "com.actelion.research.chem.phesa.pharmacophore.PPTriangleMatcher",
        "com.actelion.research.chem.mmp.MMPServices",
        "com.actelion.research.chem.phesa.VolumeGaussian",
        "com.actelion.research.chem.descriptor.pharmacophoretree.DescriptorHandlerPTree",
        "com.actelion.research.chem.descriptor.pharmacophoretree.PharmacophoreNode",
        "com.actelion.research.chem.descriptor.pharmacophoretree.PharmacophoreTree",
        "com.actelion.research.chem.descriptor.pharmacophoretree.PharmacophoreTreeGenerator",
        "com.actelion.research.chem.descriptor.pharmacophoretree.FeatureCalculator",
        "com.actelion.research.chem.descriptor.pharmacophoretree.TreeMatcher",
        "com.actelion.research.chem.shredder.FragmentGenerator",
        "com.actelion.research.chem.shredder.MoleculeShredder",
        "com.actelion.research.chem.shredder.FragmentGeometry3D",
        "com.actelion.research.chem.shredder.Fragmenter3D",
        "com.actelion.research.chem.shredder.Fragment3D",
        "com.actelion.research.chem.descriptor.flexophore.MolDistHistVizHiddenPPPoints",
        "com.actelion.research.calc.MatrixFunctions",
        "com.actelion.research.chem.conf.torsionstrain.StatisticalTorsionPotential",
        "com.actelion.research.chem.interactions.SplineFunction",
        "com.actelion.research.chem.ScaffoldHelper",
        "com.actelion.research.chem.Mutation",
        "com.actelion.research.chem.Mutator",
        "com.actelion.research.chem.mcs.SubStructSearchExhaustiveTreeWalker",
        "com.actelion.research.util.graph.complete.SolutionCompleteGraph",
        "com.actelion.research.chem.reaction.mapping.MappingScorer",
        "com.actelion.research.chem.reaction.mapping.ReactionCenterMapper",
        "com.actelion.research.chem.reaction.mapping.RootAtomPairSource",
        "com.actelion.research.chem.reaction.mapping.SimilarityGraphBasedReactionMapper",
        "com.actelion.research.chem.reaction.mapping.ChemicalRuleEnhancedReactionMapper",
        "com.actelion.research.chem.reaction.mapping.ChemicalRule",
        "com.actelion.research.gui.wmf.WMF",
        "com.actelion.research.gui.wmf.WMFGraphics",
        "com.actelion.research.gui.wmf.WMFGraphics2D",
        "com.actelion.research.chem.descriptor.DescriptorHandlerFlexophore",
        "com.actelion.research.chem.descriptor.flexophore.FlexophoreAtomContributionColors",
        "com.actelion.research.chem.descriptor.flexophore.completegraphmatcher.ObjectiveBlurFlexophoreHardMatchUncovered",
        "com.actelion.research.util.graph.complete.CompleteGraphMatcher",
        "com.actelion.research.util.convert.String2DoubleArray",
        "com.actelion.research.chem.descriptor.flexophore.MolDistHistVizEncoder",
        "com.actelion.research.calc.statistics.StatisticsOverview",
        "com.actelion.research.calc.statistics.ModelStatisticsOverview",
        "com.actelion.research.calc.statistics.ModelStatisticsOverviewMedian",
        "com.actelion.research.calc.histogram.Histogram",
        "com.actelion.research.calc.histogram.MatrixBasedHistogram",
        "com.actelion.research.chem.conf.ConformerSetGenerator",
        "com.actelion.research.util.datamodel.ByteVec",
        "com.actelion.research.chem.sar.CoreBasedSARAnalyzer",
        "com.actelion.research.chem.sar.SARScaffoldGroup",
        "com.actelion.research.chem.sar.SARScaffold",
        "com.actelion.research.calc.ArrayUtilsCalc",
        "com.actelion.research.util.SmoothingSplineInterpolator",
        "org.openmolecules.chem.conf.so.DistanceRule",
        "com.actelion.research.chem.ExtendedMoleculeFunctions",
        "com.actelion.research.chem.io.CompoundFileFilter",
        "com.actelion.research.gui.FileHelper",
        "com.actelion.research.gui.generic.GenericPolygon",
        "com.actelion.research.gui.generic.GenericRectangle",
        "com.actelion.research.chem.interactions.statistics.InteractionDistanceStatistics",
        "org.openmolecules.chem.conf.so.ConformationSelfOrganizer",
        "org.openmolecules.chem.conf.so.SelfOrganizedConformer",
        "org.openmolecules.chem.conf.so.AxialStereoRule",
        "org.openmolecules.chem.conf.so.StraightLineRule",
        "com.actelion.research.chem.descriptor.DescriptorWeightsHelper",
        "com.actelion.research.chem.descriptor.flexophore.redgraph.SubGraphIndices",
        "com.actelion.research.chem.descriptor.flexophore.generator.MultCoordFragIndex",
        "com.actelion.research.chem.descriptor.flexophore.generator.ConstantsFlexophoreGenerator",
        "com.actelion.research.chem.descriptor.flexophore.DistHistHelper",
        "com.actelion.research.chem.descriptor.flexophore.MolDistHistHelper",
        "com.actelion.research.chem.descriptor.flexophore.MolDistHist",
        "org.openmolecules.chem.conf.gen.BaseConformer",
        "org.openmolecules.chem.conf.gen.RigidFragmentCache",
        "org.openmolecules.chem.conf.gen.RigidFragmentProvider",
        "com.actelion.research.chem.io.SDFileWriter",
        "com.actelion.research.chem.reaction.SRSearcher",
        "com.actelion.research.chem.reaction.Reactor",
        "com.actelion.research.chem.reaction.SRSearcher$1",
        "com.actelion.research.chem.reaction.SRSearcher$2",
        "com.actelion.research.util.datamodel.IntArray",
        "com.actelion.research.chem.mcs.ContainerListWithIntVec",
        "com.actelion.research.chem.mcs.ListWithIntVec",
        "com.actelion.research.chem.properties.complexity.ListWithIntVecIdCode",
        "com.actelion.research.chem.phesa.pharmacophore.pp.AcceptorPoint",
        "com.actelion.research.chem.phesa.pharmacophore.pp.AliphaticPoint",
        "com.actelion.research.chem.phesa.pharmacophore.pp.AromRingPoint",
        "com.actelion.research.chem.phesa.AtomicGaussian",
        "com.actelion.research.chem.phesa.pharmacophore.pp.DonorPoint",
        "com.actelion.research.chem.phesa.pharmacophore.pp.ExitVectorPoint",
        "com.actelion.research.chem.phesa.pharmacophore.pp.PPGaussian",
        "com.actelion.research.chem.phesa.pharmacophore.pp.SimplePharmacophorePoint",
        "com.actelion.research.chem.phesa.Gaussian3D",
        "com.actelion.research.chem.hyperspace.BitSetTree",
        "com.actelion.research.chem.hyperspace.BitSetTree$Node",
        "com.actelion.research.chem.hyperspace.BitSetTree$BitSetWithRow",
        "com.actelion.research.chem.hyperspace.BitSetTree$SuperSetIterator",
        "com.actelion.research.chem.Molecule3D",
        "com.actelion.research.chem.NamedSubstituents",
        "com.actelion.research.chem.StructureInfo",
        "com.actelion.research.chem.conf.HydrogenAssembler",
        "com.actelion.research.chem.descriptor.flexophore.calculator.StructureCalculator",
        "com.actelion.research.chem.TautomerHelper",
        "com.actelion.research.chem.conf.TorsionPrediction",
        "com.actelion.research.chem.io.pdb.parser.ModelParser",
        "com.actelion.research.chem.forcefield.mmff.Csv",
        "com.actelion.research.chem.forcefield.mmff.BondStretch",
        "com.actelion.research.chem.reaction.ClassificationData",
        "com.actelion.research.chem.reaction.FunctionalGroupClassifier",
        "com.actelion.research.chem.TautomerHelper$BondOrders",
        "com.actelion.research.chem.interactions.statistics.WaterInteractionHelper",
        "com.actelion.research.util.ArrayUtils",
        "com.actelion.research.chem.CanonizerUtil",
        "com.actelion.research.chem.forcefield.mmff.type.Charge",
        "com.actelion.research.chem.RingHelper",
        "com.actelion.research.chem.conf.BondLengthSet",
        "com.actelion.research.util.Angle",
        "com.actelion.research.util.DoubleVec",
        "com.actelion.research.util.LittleEndianDataInputStream",
        "com.actelion.research.util.LittleEndianDataOutputStream",
        "com.actelion.research.chem.StructureSearch",
        "com.actelion.research.chem.StructureSearchSpecification",
        "com.actelion.research.chem.reaction.ReactionSearch",
        "com.actelion.research.chem.reaction.ReactionSearchSpecification",
        "com.actelion.research.chem.StereoIsomerEnumerator",
        "com.actelion.research.chem.descriptor.flexophore.MDHIndexTables",
        "com.actelion.research.chem.descriptor.flexophore.DistHist",
        "com.actelion.research.chem.descriptor.flexophore.ClusterNode",
        "com.actelion.research.chem.descriptor.flexophore.PPNode",
        "com.actelion.research.chem.descriptor.flexophore.MolDistHistViz",
        "com.actelion.research.chem.descriptor.flexophore.PPNodeViz",
        "com.actelion.research.chem.conf.VDWRadii",
        "com.actelion.research.util.IntArrayComparator",
        "com.actelion.research.util.SortedList",
        "com.actelion.research.util.datamodel.DoubleArray",
    }
)


read_scope.update(
    "com.actelion.research.chem.forcefield.mmff." + name
    for name in ("table.Angle", "type.Angle", "type.Atom", "OutOfPlane", "AngleBend")
)


read_scope.update(
    "com.actelion.research.chem." + name
    for name in "docking.scoring.ProbeScanning docking.scoring.ProbeScanning$Probe potentialenergy.AngleConstraint".split()
)


read_scope.update(
    {
        "com.actelion.research.chem.chemicalspaces.ptree.PharmTreeSynthonReactionHelper",
        "com.actelion.research.chem.chemicalspaces.ptree.search.FragmentPTreeSearch",
        "com.actelion.research.chem.chemicalspaces.ptree.search.SynthonPharmTreeGenerator",
        "com.actelion.research.chem.chemicalspaces.ptree.synthon.PharmTreeSynthon",
        "com.actelion.research.chem.chemicalspaces.ptree.synthon.PharmTreeSynthonLibrary",
        "com.actelion.research.chem.reaction.MCSReactionMapper",
        "com.actelion.research.chem.interactions.statistics.InteractionAtomTypeCalculator",
        "smile.math.SparseArray",
    }
)
read_scope.update(
    {
        "com.actelion.research.chem.descriptor.flexophore.generator.SubFlexophoreGenerator",
        "com.actelion.research.chem.descriptor.flexophore.MolDistHistVizFrag",
        "com.actelion.research.chem.descriptor.flexophore.MolDistHistVizHelper",
        "com.actelion.research.chem.descriptor.flexophore.MDHFeature",
        "com.actelion.research.chem.descriptor.flexophore.PPNodeVizTriangle",
        "smile.sort.QuickSelect",
    }
)
read_scope.add("com.actelion.research.chem.docking.shape.ShapeDocking")
read_scope.update(
    "com.actelion.research.chem." + name
    for name in (
        "coords.CoordinateInventor", "mcs.BondVector2IdCode", "shredder.Fragment",
        "Depictor", "phesaflex.MetropolisMonteCarloHelper",
        "properties.complexity.ModelExhaustiveStatistics",
        "properties.complexity.ResultFragmentsStatistic",
        "properties.complexity.SummaryFragments",
        "properties.complexity.SymmetryCalculator",
    )
)
read_scope.add("smile.math.Math")
read_scope.update({"org.machinelearning.svm.libsvm.svm", "smile.regression.RegressionTree"})


def mappings(api=None):
    tests = loads(output(*java("Evidence", pilot / "src", jar)))
    if api is None:
        api = read("inventory/generated.json")["api"]
    ids = set().union(*tests.values())
    require(ids <= api.keys(), "unresolved Java targets " + str(ids - api.keys()))
    return tests


def check_tests(cases):
    actual = [c.get("classname") + "." + c.get("name") for c in cases]
    calls = mappings()
    require(
        calls == read("inventory/test-api.json"),
        "stale test mapping, review and run inventory",
    )
    expected = set(calls) - {"Runner.main", "StateTrace.main"}
    require(
        set(actual) == expected and len(actual) == len(expected),
        "missing, duplicate or unclassified tests " + str(set(actual) ^ expected),
    )
    gate = read("validation/gate.json")
    require(
        gate["gate"] == "CLOSED"
        and gate["pin"] == lock["sha"]
        and len(gate["missing"]) == 6,
        "invalid gate evidence",
    )
    deviations = read("validation/deviations/open.json")
    require(
        {d["id"] for d in deviations}
        == set(gate["unresolved"])
        == {
            "graph-001",
            "graph-002",
            "search-001",
            "reaction-001",
            "shape-001",
            "shape-002",
            "depiction-001",
            "axial-001",
            "rxn-001",
            "reaction-002",
            "reaction-003",
            "reaction-004",
            "force-001",
            "force-002",
            "shape-003",
            "io-001",
            "io-002",
            "io-003",
            "matrix-001",
            "matrix-002",
            "descriptor-001",
            "descriptor-002",
            "descriptor-003",
            "interaction-001",
            "interaction-002",
            "smiles-001",
            "smiles-002",
            "smiles-003",
            "alignment-001",
            "alignment-002",
            "alignment-003",
            "pdb-001",
            "pdb-002",
            "pdb-003",
            "pdb-004",
            "prediction-001",
            "prediction-002",
            "pdb-005",
            "substructure-001",
            "substructure-003",
            "cip-001",
            "cip-002",
            "alignmentshape-001",
            "alignmentshape-002",
            "alignmentshape-003",
            "alignmentshape-004",
            "standardization-001",
            "standardization-002",
            "standardization-003",
            "alignmentshape-005",
            "alignmentshape-006",
            "atomtype-001",
            "linear-001",
            "formula-001",
            "formula-002",
            "transform-001",
            "transform-002",
            "transform-003",
            "bit-index-001",
            "similarity-001",
            "descriptor-004",
            "force-003",
            "canonical-001",
            "assignment-001",
            "ionization-001",
            "ionization-002",
            "ionization-003",
            "reaction-005",
            "docking-001",
            "docking-002",
            "docking-003",
            "force-004",
            "chirality-001",
            "chirality-002",
            "chirality-003",
            "molfile-001",
            "torsion-001",
            "torsion-002",
            "torsion-003",
            "mmp-001",
            "mmp-002",
            "mmp-003",
            "mmp-004",
            "sd-001",
            "sd-002",
            "sd-003",
            "force-005",
            "force-006",
            "idcoords-001",
            "conformerset-001",
            "correlation-001",
            "doublearray-001",
            "doublearray-002",
            "doublearray-003",
            "doublearray-004",
            "graph-003",
            "graph-004",
            "molfile-002",
            "rxn-002",
            "io-004",
            "io-005",
            "coordinates-001",
            "io-006",
            "flexophore-001",
            "flexophore-002",
            "flexophore-004",
            "search-002",
            "search-003",
            "search-004",
            "search-005",
            "search-006",
            "search-007",
            "enumeration-001",
            "enumeration-002",
            "enumeration-003",
            "force-007",
            "endian-001",
            "endian-002",
            "doublevec-001",
            "doublevec-002",
            "doublevec-003",
            "angle-001",
            "angle-002",
            "angle-003",
            "idparser-001",
            "idparser-002",
            "idparser-003",
            "idparser-004",
            "bondlength-001",
            "bondlength-002",
            "ring-001",
            "ring-002",
            "indexed-001",
            "indexed-002",
            "indexed-003",
            "indexed-004",
            "indexed-005",
            "force-008",
            "geometry-001",
            "canonizerutil-001",
            "tautomer-001",
            "tautomer-002",
            "tautomer-003",
            "oxidation-001",
            "oxidation-002",
            "oxidation-003",
            "atomfunc-001",
            "atomfunc-002",
            "atomfunc-003",
            "atomfunc-004",
            "atomfunc-005",
            "molecule3d-001",
            "molecule3d-002",
            "molecule3d-003",
            "molecule3d-004",
            "molecule3d-005",
            "molecule3d-006",
            "atomedit-001",
            "atomedit-002",
            "atomedit-003",
            "atomedit-004",
            "atomedit-005",
            "canonical-002",
            "canonical-003",
            "canonical-004",
            "canonical-005",
            "canonical-006",
            "hassembly-001",
            "hassembly-002",
            "hassembly-003",
            "graphedit-001",
            "graphedit-003",
            "names-001",
            "names-002",
            "names-003",
            "stereoedit-001",
            "stereoedit-002",
            "stereoedit-003",
            "stereoedit-004",
            "graphedit-004",
            "pdb-006",
            "pdb-007",
            "pdb-008",
            "pdb-009",
            "pdb-010",
            "pdb-011",
            "pdb-012",
            "graphedit-005",
            "tautomer-004",
            "tautomer-005",
            "arrayutils-001",
            "arrayutils-002",
            "arrayutils-003",
            "pdb-013",
            "pdb-014",
            "pdb-015",
            "pdb-016",
            "pdb-017",
            "pdb-018",
            "rotation-001",
            "rotation-002",
            "rotation-003",
            "rotation-004",
            "rotation-005",
            "functional-001",
            "functional-002",
            "force-009",
            "force-010",
            "mmcif-001",
            "mmcif-002",
            "mmcif-003",
            "mmcif-004",
            "mmcif-005",
            "mmcif-006",
            "mmcif-007",
            "force-011",
            "force-012",
            "drawing-001",
            "drawing-002",
            "drawing-003",
            "drawing-004",
            "drawing-005",
            "reaction-006",
            "reaction-007",
            "reaction-008",
            "reaction-009",
            "force-013",
            "force-014",
            "dwar-001",
            "dwar-002",
            "dwar-003",
            "dwar-004",
            "dwar-005",
            "dwar-006",
            "dwar-007",
            "dwar-008",
            "dwar-009",
            "dwar-010",
            "reactionindex-001",
            "reactionindex-002",
            "reactionindex-003",
            "reactionindex-004",
            "force-015",
            "force-016",
            "depictview-001",
            "depictview-002",
            "depictview-003",
            "depictview-004",
            "depictview-005",
            "depictview-006",
            "binarydecoder-001",
            "binaryencoder-001",
            "transformer-001",
            "transformer-002",
            "transformer-003",
            "transformer-004",
            "force-017",
            "force-018",
            "markush-001",
            "markush-002",
            "markush-003",
            "markush-004",
            "abstractparser-001",
            "abstractparser-002",
            "abstractparser-003",
            "mol2-001",
            "mol2-002",
            "mol2-003",
            "mol2-004",
            "mol2-005",
            "mol2-006",
            "co2-001",
            "reaction-010",
            "reaction-011",
            "reaction-012",
            "reaction-013",
            "reaction-014",
            "docking-004",
            "expmap-001",
            "rotationderivatives-001",
            "docking-005",
            "docking-006",
            "bitsettree-001",
            "bitsettree-002",
            "bitsettree-003",
            "bitsettree-004",
            "bitsettree-005",
            "bitsettree-006",
            "stereobond-001",
            "stereobond-002",
            "stereobond-003",
            "docking-007",
            "docking-008",
            "ppoint-001",
            "ppoint-002",
            "ppoint-003",
            "ppoint-004",
            "ppoint-005",
            "ppoint-006",
            "shape-004",
            "shape-005",
            "shape-006",
            "shape-007",
            "mcs-001",
            "mcs-002",
            "mcs-003",
            "fragmentlist-001",
            "fragmentlist-002",
            "fragmentlist-003",
            "alignmentshape-007",
            "alignmentshape-008",
            "alignmentshape-009",
            "mcs-004",
            "srsearch-001",
            "srsearch-002",
            "srsearch-003",
            "intarray-001",
            "intarray-002",
            "intarray-003",
            "intarray-004",
            "intarray-005",
            "fraggen-001",
            "fraggen-002",
            "fraggen-003",
            "fraggen-004",
            "conformergen-001",
            "conformergen-002",
            "conformergen-003",
            "conformergen-004",
            "bitarray-001",
            "bitarray-002",
            "bitarray-003",
            "rxsearch-001",
            "rxsearch-002",
            "rxsearch-003",
            "rigidfragment-001",
            "rigidfragment-002",
            "rigidfragment-003",
            "sd-004",
            "sd-005",
            "molfile-003",
            "reactor-001",
            "reactor-002",
            "reactor-003",
            "reactor-004",
            "reactor-006",
            "racemate-001",
            "reaction-015",
            "subgraph-001",
            "subgraph-002",
            "subgraph-003",
            "conformergen-005",
            "rigidfragment-004",
            "disthist-001",
            "disthist-002",
            "disthist-003",
            "canonical-007",
            "selforganizer-001",
            "selforganizer-002",
            "selforganizer-003",
            "ppnode-001",
            "ppnode-002",
            "ppnode-003",
            "ppnode-004",
            "ppnode-005",
            "ppnode-006",
            "ppnode-007",
            "ppnode-008",
            "matrix-003",
            "matrix-004",
            "matrix-005",
            "matrix-006",
            "extfunc-001",
            "extfunc-002",
            "extfunc-003",
            "extfunc-004",
            "selforganizer-004",
            "selforganizer-005",
            "selforganizer-006",
            "extfunc-005",
            "extfunc-006",
            "extfunc-007",
            "extfunc-008",
            "extfunc-009",
            "compoundfile-001",
            "compoundfile-002",
            "compoundfile-003",
            "compoundfile-004",
            "compoundfile-005",
            "compoundfile-006",
            "compoundfile-007",
            "compoundfile-008",
            "compoundfile-009",
            "matrix-007",
            "polygon-001",
            "interaction-004",
            "interaction-005",
            "interaction-006",
            "interaction-007",
            "intvec-001",
            "intvec-002",
            "intvec-003",
            "intvec-004",
            "intvec-005",
            "intvec-006",
            "intvec-007",
            "intvec-008",
            "intvec-009",
            "arraycalc-001",
            "arraycalc-002",
            "arraycalc-003",
            "arraycalc-004",
            "arraycalc-005",
            "arraycalc-006",
            "intvec-010",
            "intvec-011",
            "intvec-012",
            "intvec-013",
            "intvec-014",
            "intvec-015",
            "intvec-016",
            "intvec-017",
            "moledit-001",
            "moledit-002",
            "moledit-003",
            "force-019",
            "force-020",
            "arraycalc-007",
            "arraycalc-008",
            "arraycalc-009",
            "arraycalc-010",
            "arraycalc-011",
            "arraycalc-012",
            "moledit-004",
            "sar-001",
            "bytevec-001",
            "bytevec-002",
            "bytevec-003",
            "bytevec-004",
            "bytevec-005",
            "bytevec-006",
            "docking-009",
            "docking-010",
            "docking-011",
            "conformerset-002",
            "docking-013",
            "docking-012",
            "rdfile-001",
            "rdfile-002",
            "rdfile-003",
            "rdfile-004",
            "rdfile-005",
            "rdfile-006",
            "rdfile-007",
            "histogram-001",
            "histogram-002",
            "histogram-003",
            "histogram-004",
            "histogram-005",
            "histogram-006",
            "histogram-007",
            "structurecalc-001",
            "structurecalc-002",
            "structurecalc-003",
            "structurecalc-004",
            "structurecalc-005",
            "extfunc-010",
            "extfunc-011",
            "extfunc-012",
            "moldisthist-001",
            "moldisthist-002",
            "moldisthist-003",
            "moldisthist-004",
            "moldisthist-005",
            "moldisthist-006",
            "moldisthist-007",
            "moldisthist-008",
            "moldisthist-009",
            "statistics-001",
            "statistics-002",
            "statistics-003",
            "statistics-004",
            "statistics-005",
            "statistics-006",
            "structurecalc-006",
            "structurecalc-007",
            "moldisthist-010",
            "moldisthist-011",
            "matrix-008",
            "matrix-009",
            "matrix-010",
            "matrix-011",
            "matrix-012",
            "matrix-013",
            "wmf-001",
            "wmf-002",
            "wmf-003",
            "wmf-004",
            "wmf-005",
            "wmf-006",
            "flexmatch-001",
            "flexmatch-002",
            "flexmatch-003",
            "flexmatch-004",
            "flexmatch-005",
            "flexmatch-006",
            "flexmatch-007",
            "flexmatch-008",
            "flexmatch-009",
            "mapper-001",
            "mapper-002",
            "mapper-003",
            "mapper-004",
            "mapper-005",
            "mapper-006",
            "flexmatch-010",
            "chirality-004",
            "scaffold-001",
            "scaffold-002",
            "mutator-001",
            "mutator-002",
            "mutator-003",
            "mutator-004",
            "mutator-005",
            "mutator-006",
            "mutator-007",
            "mutator-008",
            "treewalk-001",
            "treewalk-002",
            "treewalk-003",
            "treewalk-004",
            "mmffparam-001",
            "mfun-001",
            "mfun-002",
            "mfun-003",
            "mfun-004",
            "mfun-005",
            "mfun-006",
            "torsion-004",
            "frag3d-001",
            "frag3d-002",
            "frag3d-003",
            "frag3d-004",
            "boron-001",
            "hidden-001",
            "hidden-002",
            "hidden-003",
            "hidden-004",
            "hidden-005",
            "volumegaussian-001",
            "volumegaussian-002",
            "volumegaussian-003",
            "volumegaussian-004",
            "ptree-001",
            "ptree-002",
            "ptree-003",
            "ptree-004",
            "ptree-005",
            "ptree-006",
            "ptree-007",
            "ptree-008",
            "ptree-009",
            "ptree-010",
            "ptree-011",
            "dative-001",
            "dative-002",
            "dative-003",
            "mmp-005",
            "mmp-006",
            "mmp-007",
            "mmp-008",
            "mmp-009",
            "smiles-004",
            "synthon-001",
            "synthon-002",
            "synthon-003",
            "pptriangle-001",
            "pptriangle-002",
            "pptriangle-003",
            "pptriangle-004",
            "diastereo-001",
            "diastereo-002",
            "descriptor-005",
            "phesaopt-001",
            "phesaopt-002",
            "geometrycalc-001",
            "geometrycalc-002",
            "molgrid-001",
            "molgrid-002",
            "hose-001",
            "hose-002",
            "cdx-001",
            "cdx-002",
            "cdx-003",
            "cdx-004",
            "descrouting-001",
            "descrouting-002",
            "descrouting-003",
            "phesamath-001",
            "phesamath-002",
            "phesamath-003",
            "docking-014",
            "precision-001",
            "precision-002",
            "fragsearch-001",
            "fragsearch-002",
            "fragsearch-003",
            "fragsearch-004",
            "fragsearch-005",
            "fragsearch-006",
            "fragsearch-007",
            "fragsearch-008",
            "interaction-008",
            "smilemath-001",
            "smilemath-002",
            "smilemath-003",
            "smilemath-004",
            "smilemath-005",
            "mcsmap-001",
            "cdx-005",
            "cdx-006",
            "cdx-007",
            "cdx-008",
            "cdx-009",
            "cdx-010",
            "cdx-011",
            "cdx-012",
            "cdx-013",
            "cdx-014",
            "divergence-001",
            "divergence-002",
            "subflex-001",
            "subflex-002",
            "subflex-003",
            "alignmentshape-010",
            "smilearray-001",
            "smilearray-002",
            "vizhelper-001",
            "vizhelper-002",
            "vizhelper-003",
            "rescale-001",
            "rescale-002",
            "smileroot-001",
            "smileroot-002",
            "conformerset-003",
            "molfile-004",
            "rxn-003",
            "rxn-004",
            "rxn-005",
            "rxn-006",
            "smilecorr-001",
            "smilecorr-002",
            "smilecorr-003",
            "quickselect-001",
            "mmffparam-002",
            "arrayrows-001",
            "depiction-002",
            "depiction-003",
            "svg-001",
            "svg-002",
            "svg-003",
            "svg-004",
            "svg-005",
            "svg-006",
            "smiles-005",
            "smiles-006",
            "smiles-007",
            "structurecalc-008",
            "complexity-001",
            "smiles-008",
            "complexity-002",
            "depiction-004",
            "depiction-005",
            "depiction-006",
            "svg-007",
            "rotation-006",
            "inventor-001",
            "bondvector-001",
            "inventor-002",
            "smiles-009",
            "mmffparam-003",
            "mcs-005",
            "mcs-006",
            "mcs-007",
            "shredder-001",
            "shredder-002",
            "shredder-003",
            "phesamath-004",
            "stereobond-004",
            "phesamath-005",
            "smiles-010",
            "structurecalc-009",
            "structurecalc-010",
            "phesamath-006",
            "smiles-011",
            "molfile-005",
            "dbreaction-001",
            "rss-001",
            "rxncodec-001",
            "aromaticity-001",
            "aromaticity-002",
            "rxsearch-004",
            "search-008",
            "inventor-003",
            "docking-015",
            "ode-001",
            "ode-002",
            "phesa-table-001",
            "docking-016",
            "selforganizer-007",
            "ring-004",
            "extfunc-013",
            "automap-001",
            "search-009",
            "ppnode-009",
            "conformergen-006",
            "flexogen-001",
            "shape-008",
            "shape-009",
            "chemspace-001",
            "syncreator-001",
            "disthist-004",
            "flexentity-001",
            "structurecalc-011",
            "molecule3d-007",
            "conformergen-007",
            "alignmentshape-011",
            "docking-017",
            "descriptor-006",
            "descriptor-007",
            "descriptor-008",
            "fragmentestimate-001",
            "conformergen-008",
            "graphwalker-001",
            "smiles-012",
            "mmcif-008",
            "pdb-019",
            "pls-001",
            "som-001",
            "som-002",
            "som-003",
            "stringfunctions-001",
            "knn-001",
            "similaritymc-001",
            "clusterer-001",
            "linear-002",
            "fractal-001",
            "fractal-002",
            "fragmentids-001",
            "overlap-001",
            "overlap-002",
            "mmp-010",
            "mmp-014",
            "mmp-011",
            "mmp-012",
            "clusterkey-001",
            "diversity-001",
            "intqueue-001",
            "window-001",
            "fragmentgraph-001",
            "ptree-012",
            "sar-002",
            "subgraph-004",
            "subgraph-005",
            "chirality-005",
            "iocl-001",
            "editorstate-001",
            "editorstereo-001",
            "editorundo-001",
            "smilechol-001",
            "smilelu-001",
            "smilesvd-001",
            "smiledata-001",
            "nativemdl-001",
            "cdx-015",
            "chemistryview-001",
            "chemistryview-002",
            "structureview-001",
            "pharmgraph-001",
            "rigidfragment-005",
            "commandline-001",
            "formatter-001",
            "smilegauss-001",
            "smilemixture-001",
            "colorhelper-001",
            "highlightmix-001",
            "pipeline-001",
            "boxcox-001",
            "pls-002",
            "regparams-001",
            "hashsetint-001",
            "matrixsparse-001",
            "tablemodel-001",
            "customatom-001",
            "pruningbar-001",
            "torsion-005",
            "smileforest-001",
            "smiletrainer-001",
            "smiletree-001",
            "surfacearea-001",
            "enumeration-004",
            "sketch-001",
            "sketch-002",
            "sketch-003",
            "analyticalsvr-001",
            "modelxy-001",
            "clipboard-001",
            "clipboard-002",
            "smilenn-001",
            "histogram-008",
            "median-001",
            "dnd-001",
            "smilebbd-001",
            "smilekernel-001",
            "smilekmeans-001",
            "parserutils-001",
            "parserutils-002",
            "compoundcollection-001",
            "quicksort-001",
            "smileheap-001",
            "smilebasis-001",
            "smilecomplex-001",
            "queryeditor-001",
            "substructure-004",
            "mmffparam-004",
            "smilelinkage-001",
            "smilepdist-001",
            "spanningtree-001",
            "queryeditor-002",
            "substructure-005",
            "goodturing-001",
            "smileminimum-001",
            "smileweights-001",
            "modelerror-001",
            "smilelanczos-001",
            "wmf-007",
            "errorreport-001",
            "uniquelist-001",
            "slidingwindow-001",
            "verticalflow-001",
            "bondvector-002",
            "frag3d-005",
            "structureselection-001",
            "molfile-006",
            "smilecov-001",
            "hidden-006",
            "smiles-013",
            "docking-018",
            "ring-005",
            "reaction-016",
            "canonical-008",
            "canonical-009",
            "canonical-010",
            "hidden-007",
            "vizhelper-004",
            "editorstate-002",
            "numerical-001",
            "cdx-016",
            "ring-006",
            "mmp-015",
            "complexity-003",
            "reaction-017",
            "reaction-018",
            "reaction-019",
            "pdb-020",
            "smilemixture-002",
            "smilepair-001",
            "pdb-021",
            "chirality-006",
            "torsion-006",
            "chirality-007",
            "numerical-002",
            "numerical-003",
            "docking-019",
            "scale-001",
            "numbercodec-001",
            "spiro-001",
            "byteorder-001",
            "doubleformat-001",
            "linefind-001",
            "pointgrid-001",
            "functional-003",
            "pdb-022",
            "pdb-023",
            "canonical-012",
            "canonical-013",
            "regparams-002",
            "som-004",
            "som-005",
            "som-006",
            "canonical-014",
            "canonical-015",
            "force-021",
            "torsion-007",
            "torsion-008",
            "torsion-009",
            "mapper-007",
        }
        and len(deviations) == len(gate["unresolved"]) == 897,
        "review discrepancy registry",
    )
    for d in deviations:
        require(
            d["test"] in expected
            and d["control"] in expected
            and d["pin"] == lock["sha"]
            and Path(d["evidence"]).is_file()
            and d["status"] == "pending-maintainer-review",
            "unresolved deviation record",
        )


def reach(xml, folder=local):
    """Relate runtime entry to source signatures without granting semantic coverage."""
    from collections import defaultdict

    inventory = read("inventory/generated.json")
    require(inventory["pin"] == lock["sha"], "inventory pin")
    methods = {
        key
        for key, entry in inventory["api"].items()
        if "public" in entry["modifiers"] and entry["kind"] in {"METHOD", "CONSTRUCTOR"}
    }
    witnesses = read("inventory/test-api.json")
    calls = set().union(*witnesses.values())
    hits = set()
    for cls in ET.parse(xml).iter("class"):
        owner = cls.get("name").replace("/", ".")
        for method in cls.findall("method"):
            counter = method.find("counter[@type='METHOD']")
            if counter is not None and int(counter.get("covered")):
                hits.add(owner + "#" + method.get("name") + method.get("desc"))
    groups = defaultdict(lambda: dict(public=0, entered=0, explicit=0, both=0))
    missing = []
    for key in sorted(methods):
        package = key.split("#")[0].rsplit(".", 1)[0]
        row = groups[package]
        row["public"] += 1
        row["entered"] += key in hits
        row["explicit"] += key in calls
        row["both"] += key in calls and key in hits
        if key not in hits:
            missing.append(key)
    totals = {
        field: sum(v[field] for v in groups.values())
        for field in ("public", "entered", "explicit", "both")
    }
    require(methods >= calls and totals["entered"] > 0, "coverage join")
    write(
        folder / "reach.json",
        dict(pin=lock["sha"], jar=sha(jar), totals=totals, packages=groups),
    )
    write(folder / "unentered.json", missing)
    import scope

    scope.capture(inventory, witnesses, hits, xml, totals, folder)
    print("Public method and constructor coverage", totals)
