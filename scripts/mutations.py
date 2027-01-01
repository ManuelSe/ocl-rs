"""Compile independent source mutants outside the pin. Require specific scientific failures."""

import os
import re
import tempfile
from concurrent.futures import ThreadPoolExecutor
from common import (
    drawing_flags,
    Path,
    pilot,
    local,
    jar,
    read,
    sha,
    up,
    require,
    java,
    output,
    run,
    write,
    dump,
    loads,
    schema,
)
import states

# target, literal return expression, replacement, witness case, expected predicate
changes = [
    ("Molecule", "mAtomCharge[atom]", "-mAtomCharge[atom]", "ionize", "'net'"),
    ("Molecule", "mAtomMass[atom]", "0", "mass", "'mass'"),
    ("Molecule", "Math.abs(mAtomMapNo[atom])", "0", "hydrogen-map", "'maps'"),
    (
        "Molecule",
        "(mAtomFlags[atom] & cAtomFlagsCIPParity) >> cAtomFlagsCIPParityShift",
        "0",
        "rr",
        "'cip'",
    ),
    (
        "Molecule",
        "(mBondFlags[bond] & cBondFlagsCIPParity) >> cBondFlagsCIPParityShift",
        "0",
        "trans",
        "'bondCip'",
    ),
    (
        "ExtendedMolecule",
        "(mRingSet != null && bond<mBonds) ?\n\t\t\t\tmRingSet.getBondRingSize(bond) : 0",
        "0",
        "macro",
        "ring edge",
    ),
]


def test():
    inputs = read(states.spec)
    schema("states").validate(inputs)
    facts = read(states.facts)
    schema("state-facts").validate(facts)
    measured = []
    for owner, old, new, name, predicate in changes:
        case = next(c for c in inputs["cases"] if c["id"] == name)
        checks = dict(
            facts=[x for x in facts["facts"] if x["at"] == name], identities=[]
        )

        def observe(command):
            rows = [loads(output(*command, input=dump(case) + "\n", timeout=30))]
            schema("traces").validate(rows)
            return rows

        states.science([case], observe(java("StateTrace")), checks)
        with tempfile.TemporaryDirectory() as tmp:
            original = (
                source_path(owner)
            )
            source = Path(tmp) / original.name
            text = original.read_text()
            pattern = "return " + old + ";"
            require(text.count(pattern) == 1, "mutation precondition " + name)
            source.write_text(text.replace(pattern, "return " + new + ";"))
            run(
                "javac",
                "-proc:none",
                "-Xlint:-options",
                "--release",
                "8",
                "-classpath",
                jar,
                "-d",
                tmp,
                source,
            )
            command = java("StateTrace")
            command[command.index("-cp") + 1] = (
                tmp + os.pathsep + command[command.index("-cp") + 1]
            )
            rows = observe(command)
            try:
                states.science([case], rows, checks)
            except ValueError as err:
                require(predicate in str(err), "unexpected mutant failure " + str(err))
                measured.append(dict(case=name, source=sha(source), caught=str(err)))
                print("killed", name, str(err))
            else:
                raise ValueError("surviving mutant " + name)
    write(local / "mutations.json", dict(jar=sha(jar), killed=measured))


def domain_specs():
    # Owner, source edit, witness and unique prefix of the intended assertion.
    return [
        (
            "conf/Conformer",
            "return -Math.atan2(v2.getLength() * v1.dot(n2), n1.dot(n2));",
            "return Math.atan2(v2.getLength() * v1.dot(n2), n1.dot(n2));",
            "EnsembleTest",
            "coordinateControls",
            "assertEquals( determinant(rear, front, axis)",
        ),
        (
            "forcefield/mmff/table/Charge",
            "return sign * get_bci_f(a2lo, 3);",
            "return -sign * get_bci_f(a2lo, 3);",
            "ParameterTest",
            "exhaustiveBondChargeLookup",
            "assertEquals(-delta, t.getPartial(kind,i,j)",
        ),
        (
            "forcefield/mmff/BondStretch",
            "grad[3*a1 + i] += dE_dr",
            "grad[3*a1 + i] -= dE_dr",
            "MechanicsTest",
            "individualEnergyTerms",
            "assertEquals( numeric, g[i],",
        ),
        (
            "docking/scoring/plp/PLPTerm",
            "return energy;",
            "return -energy;",
            "DockingTest",
            "piecewiseScoreAndLigandGradient",
            "assertEquals(values[i], evaluate(term, r, grad)",
        ),
        (
            "phesa/Gaussian3D",
            "return Vij;",
            "return 0.5 * Vij;",
            "ShapeTest",
            "independentProductIntegral",
            "assertEquals(expected, result, expected * 1.27e-5",
        ),
        (
            "SSSearcherWithIndex",
            "1L << (63-i%64)",
            "1L << (i%64)",
            "FingerprintTest",
            "keyOrderAndTraversal",
            "assertEquals(bits.get(i), (words[i / 64]",
        ),
        (
            "conf/BondAngleSet",
            "return (i1 < i2) ?",
            "return true ? 0 : (i1 < i2) ?",
            "BridgeTest",
            "unminimizedBridgeheads",
            "assertEquals(angle, angles.getAngle(a,",
        ),
        (
            "SSSearcher",
            "addMatchIfQualifies(countMode);",
            "addMatchIfQualifies(countMode == cCountModeRigorous ? cCountModeOverlapping : countMode);",
            "SearchReactionTest",
            "countModesAndEmbeddings",
            "assertEquals(c.counts[i], s.findFragmentInMolecule(",
        ),
        (
            "reaction/Reaction",
            "reactant.getBondOrder(rBond) != product.getBondOrder(pBond)",
            "false",
            "SearchReactionTest",
            "mappedRoundTripAndLostMappingControl",
            "assertArrayEquals(e.center,",
        ),
        (
            "reaction/Transformer",
            "mMinFreeValence[k] > mTargetMolecule.getFreeValence(matchingAtom[k])",
            "false",
            "SearchReactionTest",
            "bondTransformationAndValenceGuard",
            'assertEquals(0, t.setMolecule(Runner.parse("CC(C)(C)O")',
        ),
        (
            "io/RDFileParser",
            "Reaction rxn = null;\n\t\tmDataMap.clear();",
            "Reaction rxn = null;",
            "ReactionFileTest",
            "rdFieldsStayWithTheirRecord",
            'assertEquals(i == 0 ? "β" : null, reader.getFieldData("label"))',
        ),
        (
            "MolfileParser",
            "mMol.setAtomMass(atom,value);",
            "mMol.setAtomMass(atom,0);",
            "FormatTest",
            "handDrawnSalt",
            "assertArrayEquals( c.atoms[i],",
        ),
        (
            "AbstractDepictor",
            "if ((mDisplayMode & cDModeNoImplicitHydrogen) == 0)",
            "if (true)",
            "DepictionTest",
            "isotopeAndHydrogen",
            'assertEquals(List.of("13", "C", "O"),',
        ),
        (
            "ExtendedMolecule",
            "return orthoSubstituentCount1 + orthoSubstituentCount2 > 2;",
            "return orthoSubstituentCount1 + orthoSubstituentCount2 >= 2;",
            "AxialTest",
            "stericEligibilityAndSymmetry",
            "assertFalse(free.isBINAPChiralityBond(",
        ),
        (
            "conf/SymmetryCorrectedRMSDCalculator",
            "rmsd/=assignments.length;",
            "rmsd/=3*assignments.length;",
            "DockingTest",
            "assignmentCorrectsPermutationButPreservesPoseAndType",
            'assertEquals(1.5, rmsd(points("CO",',
        ),
        (
            "descriptor/DescriptorHandlerIntVector",
            "matching += Math.min(d1[i], d2[i]);",
            "matching += Math.max(d1[i], d2[i]);",
            "DescriptorAuditTest",
            "countControl",
            "assertEquals(0f, h.getSimilarity(new int[] {0, 1},",
        ),
        (
            "descriptor/DescriptorHandlerSkeletonSpheres",
            "EXACT_SPHERE_COUNT = 4;",
            "EXACT_SPHERE_COUNT = 3;",
            "DescriptorAuditTest",
            "sphereCountsFromGraphDistances",
            "assertEquals(expected, observed);",
        ),
        (
            "prediction/PolarSurfaceAreaPredictor",
            "psa += count[i] * cTPSAIncrement[i];",
            "psa += Math.min(count[i], 1) * cTPSAIncrement[i];",
            "PredictionAuditTest",
            "neutralPropertyPanel",
            "assertEquals(expected, calc.getPolarSurfaceArea(),",
        ),
        (
            "prediction/DrugScoreCalculator",
            "drugScore *= 0.60;",
            "drugScore *= 0.80;",
            "PredictionAuditTest",
            "scoreAndValuationBoundaries",
            "assertEquals(center * 0.8 * 0.6,",
        ),
        (
            "conf/Conformer",
            "enantiomer.setZ(atom, -mCoordinates[atom].z);",
            "enantiomer.setZ(atom, mCoordinates[atom].z);",
            "PopulationAuditTest",
            "mirrorPreservesIntramolecularEnergy",
            "assertTrue(c.hand * a.dot(b.cross(d))",
        ),
        (
            "Coordinates",
            "return new Coordinates(y*c.z-z*c.y, -(x*c.z-z*c.x), x*c.y-y*c.x);",
            "return new Coordinates(z*c.y-y*c.z, x*c.z-z*c.x, y*c.x-x*c.y);",
            "PopulationAuditTest",
            "idealButaneBasinLabels",
            "assertEquals(1, state(frame));",
        ),
        (
            "alignment3d/transformation/Quaternion",
            "this.q3 = s*axis.z;",
            "this.q3 = -s*axis.z;",
            "AlignmentAuditTest",
            "signedAxisAndSequenceRoundTrip",
            "assertEquals(0, turn(q,v).distance(expected), EPS);",
        ),
        (
            "phesa/PheSAAlignment",
            "atomOverlap/(tverskyCoeff*Obb+(1.0-tverskyCoeff)*Oaa)",
            "atomOverlap/(tverskyCoeff*Oaa+(1.0-tverskyCoeff)*Obb)",
            "ShapeAlignmentAuditTest",
            "centeredGaussianControl",
            "assertEquals(shape(a,b,mode), r[2], 5e-5);",
        ),
        (
            "phesa/PheSAAlignment",
            "(1.0-ppWeight)*atomSimilarity + ppWeight*ppSimilarity",
            "ppWeight*atomSimilarity + (1.0-ppWeight)*ppSimilarity",
            "ShapeAlignmentAuditTest",
            "explicitWeightControl",
            "assertEquals(weight*r[1] + (1-weight)*r[2],",
        ),
        (
            "phesaflex/EvaluableFlexibleOverlap",
            "updateDihedralAngles();",
            "// omit torsion updates",
            "ShapeAlignmentAuditTest",
            "flexibleTorsionControl",
            "assertTrue(fit.getAtomCoordinates(1).distance(fit.getAtomCoordinates(4)) > 3.7);",
        ),
        (
            "phesaflex/EvaluableFlexibleOverlap",
            "Translation t = new Translation(v[0],v[1],v[2]);",
            "Translation t = new Translation(v[0],0,v[2]);",
            "FlexibleSearchAuditTest",
            "independentStateControl",
            "assertNotEquals(original[v.length],moved[v.length],1e-5);",
        ),
        (
            "optimization/MCHelper",
            "double TEMPERATURE = 0.0043;",
            "double TEMPERATURE = 4.3;",
            "FlexibleSearchAuditTest",
            "metropolisControl",
            "assertFalse(mc.accept(1.0,0.95));",
        ),
        (
            "reaction/ReactionEncoder",
            "if ((mode & INCLUDE_CATALYSTS) != 0",
            "if ((mode & INCLUDE_CATALYSTS) == 0",
            "CatalystTest",
            "catalystChannels",
            "assertEquals(expected, complete.getCatalysts(), text);",
        ),
        (
            "reaction/Reaction",
            "mCatalyst.add(new StereoMolecule(rxn.getCatalyst(i)));",
            "mCatalyst.add(rxn.getCatalyst(i));",
            "CatalystTest",
            "copyEditAndRemove",
            "assertEquals(28, r.getCatalyst(0).getAtomicNo(0),",
        ),
        (
            "Coordinates",
            "return -Math.atan2(v2.getLength() * v1.dot(n2), n1.dot(n2));",
            "return Math.atan2(v2.getLength() * v1.dot(n2), n1.dot(n2));",
            "CoordinateTest",
            "signedTorsionAndReflection",
            "assertEquals(-angle, Coordinates.getDihedral(a, b, c, d), EPS);",
        ),
        (
            "forcefield/mmff/VanDerWaals",
            "wd *= table.vdws.daeps;",
            "wd *= 1.0;",
            "MmffPanelTest",
            "waterPairAtBufferedRadius",
            "assertEquals(depth[n], pair.well_depth, 1e-14);",
        ),
        (
            "descriptor/DescriptorEncoder",
            "encodeBits(idBits, PAIR_BITS);",
            "encodeBits(countBits, PAIR_BITS);",
            "CodecPanelTest",
            "pairHeader",
            "assertArrayEquals(expected.getBytes(US_ASCII), codec.encodePairs(pairs));",
        ),
        (
            "IsotopeHelper",
            "return sIsotope[atomicNo][i].percentage;",
            "return sIsotope[atomicNo][i].percentage / 100.0;",
            "LookupPanelTest",
            "sourceToIsotopeIndex",
            "assertEquals(Double.parseDouble(row.group(3)), abundance);",
        ),
        (
            "forcefield/mmff/Electrostatic",
            "-332.0716 * (distModel ? 2.0 : 1.0)",
            "-332.0716 * (distModel ? 1.0 : 1.0)",
            "ElectrostaticTest",
            "bufferedPair",
            "assertArrayEquals(want, gradient, 3e-13);",
        ),
        (
            "forcefield/mmff/Electrostatic",
            "length() < nonbondedCutoff",
            "length() <= nonbondedCutoff",
            "ElectrostaticTest",
            "constructorAndCutoffs",
            "assertEquals(cutoff > 5 ? 1 : 0, terms.size());",
        ),
        (
            "Coordinates",
            "c.distSq()<0.05",
            "c.distSq()<0.001",
            "CoordinateTest",
            "mirrorThreshold",
            "assertEquals(sign * y, image.z, EPS);",
        ),
        (
            "descriptor/DescriptorEncoder",
            "int valueBits = getNeededBits(maxValue);",
            "int valueBits = Math.max(3,getNeededBits(maxValue));",
            "CodecPanelTest",
            "variableWidths",
            'assertArrayEquals("46N".getBytes(US_ASCII), codec.encodeIntArray2D(tiny));',
        ),
        (
            "forcefield/mmff/SortedPair",
            "return Integer.hashCode(a) ^ Integer.hashCode(b);",
            "return 0;",
            "ElectrostaticTest",
            "pairKeys",
            "assertEquals(3, first.hashCode());",
        ),
        (
            "prediction/ParameterizedStringList",
            "mType = t;",
            "mType = t & 3;",
            "LookupPanelTest",
            "orderedPredictionDetails",
            "assertEquals(tag, list.getStringTypeAt(list.getSize() - 1));",
        ),
        (
            "IsotopeHelper",
            "absoluteMass;\n\t\treturn Double.NaN;",
            "absoluteMass;\n\t\treturn mass == 999 ? 0 : Double.NaN;",
            "LookupPanelTest",
            "lookupOwnershipAndMissingMass",
            "assertTrue(Double.isNaN(getAbsoluteMass(6, 999)));",
        ),
        (
            "docking/scoring/ChemPLP",
            "return energy - deltaE;",
            "return energy - Math.min(deltaE, STRAIN_CUTOFF);",
            "DockRankingAuditTest",
            "strainAndRankingAreDistinct",
            "assertEquals(-10.2, p.getScore(), 1e-12);",
        ),
        (
            "conf/TorsionDescriptor",
            "return Math.sqrt(difSum) / ((float)Math.PI * weightSum);",
            "return Math.sqrt(difSum) / (2f * (float)Math.PI * weightSum);",
            "ConformerApiTest",
            "circularDistance",
            "assertEquals(Math.abs(d) / 180., exact.getDissimilarity(zero.getTorsionDescriptor()), 2e-7);",
        ),
        (
            "descriptor/pharmacophoretree/HungarianAlgorithm",
            "cost [i][j] = (maxWeight - cost [i][j]);",
            "cost [i][j] = (maxWeight + cost [i][j]);",
            "AssignmentPanelTest",
            "exhaustiveSmallMatrices",
            "assertEquals(optimum(saved, 0, 0, max), score);",
        ),
        (
            "phesa/pharmacophore/pp/ChargePoint",
            "com.scale(1.0/(neighbours.size()+1));",
            "com.scale(1.0/neighbours.size());",
            "IonizationAuditTest",
            "tetrazoleCenter",
            "assertEquals(2.5, c.x);",
        ),
        (
            "forcefield/mmff/TorsionAngle",
            "v2*(1.0 - cos2Phi)",
            "v2*(1.0 + cos2Phi)",
            "TorsionParameterAuditTest",
            "ordinaryAngles",
            "assertEquals(v.energy(x), term.getEnergy(q.positions(n, x)), 3e-13, label);",
        ),
        (
            "Canonizer",
            "encodeBits(mMol.getAtomMass(mGraphAtom[atom]), 8);",
            "encodeBits(mMol.getAtomMass(mGraphAtom[atom]) & ~1, 8);",
            "PseudoStereoTest",
            "isotopeBreaksMirrorSymmetry",
            "assertEquals(13, restored.getAtomMass(map[site]));",
        ),
        (
            "reaction/ReactionEncoder",
            "sb.append(canonizer.getEncodedCoordinates(true));",
            "sb.append(canonizer.getEncodedCoordinates(false));",
            "CatalystStereoTest",
            "absoluteCatalystGeometry",
            "assertEquals(3 + v[0], m.getAtomX(a), 0.056);",
        ),
        (
            "mmp/MMPFragmenter",
            "KEYS_MIN_ATOMS = 4;",
            "KEYS_MIN_ATOMS = 5;",
            "MmpFragmentPanelTest",
            "exhaustiveChainCuts",
            "assertEquals(expected, actual);",
        ),
        (
            "docking/DockingEngine",
            "if(energy < resultList.get(index).energy)",
            "if(energy > resultList.get(index).energy)",
            "DockingEngineTest",
            "rankedSearchAndReplay",
            "if (i > 0) assertTrue(results[i-1].getScore() < results[i].getScore());",
        ),
        (
            "docking/LigandPose",
            "new Random(SEED)",
            "new Random(SEED + 1)",
            "DockingEngineTest",
            "freeAndLockedTorsion",
            "assertEquals(0, Math.IEEEremainder(after[6] - before[6] - step, 2 * Math.PI), 1e-12);",
        ),
        (
            "Molecule",
            "return addMolecule(mol, 0, atoms, 0, bonds, includeExcludeGroups);",
            "return addMolecule(mol, 0, atoms, 0, bonds, true);",
            "GraphOverloadTest",
            "queryAndDirection",
            "assertEquals(include ? 5 : 4, dst.getAllAtoms());",
        ),
        (
            "ExtendedMolecule",
            "&& !neglectBond[mConnBond[graphAtom[current]][i]]",
            "&& true",
            "GraphOverloadTest",
            "virtualCuts",
            "assertEquals(1 + Integer.bitCount(mask), m.getFragmentNumbers(actual, ignored, false));",
        ),
        (
            "Canonizer",
            "mEncodedCoords = null;",
            "return;",
            "GraphOverloadTest",
            "coordinateEncodings",
            "assertEquals(!absolute, standard.equals(can.getEncodedCoordinates(absolute, shifted)));",
        ),
        (
            "ExtendedMolecule",
            "meanDistance[startAtom] /= highest;",
            "meanDistance[startAtom] /= Math.max(1, highest);",
            "TraversalAuditTest",
            "shortestPaths",
            "assertTrue(Float.isNaN(averages[i]));",
        ),
        (
            "ExtendedMolecule",
            "(!markedAtomsOnly || isMarkedAtom(candidate))",
            "true",
            "TraversalAuditTest",
            "markedFragments",
            "assertArrayEquals(expected, actual);",
        ),
        (
            "SortedStringList",
            "if (comparison == 0)\n\t\t\t\treturn -1;",
            "if (comparison == 0)\n\t\t\t\treturn index;",
            "OrderedKeysAuditTest",
            "everyGapAndBothSidesOfPowersOfTwo",
            "assertEquals(-1, labels.addString(label));",
        ),
        (
            "com.actelion.research.util.SortedList",
            "return (index < 0) ? -(index+1) : index+1;",
            "return (index < 0) ? -(index+1) : index;",
            "OrderedKeysAuditTest",
            "everyGapAndBothSidesOfPowersOfTwo",
            "assertEquals(found ? rank + 1 : rank, numbers.getIndexAboveEqual(key));",
        ),
        (
            "com.actelion.research.calc.classification.PrecisionAndRecall",
            "return truePositive/(double)(truePositive+falseNegative);",
            "return truePositive/(double)(truePositive+falsePositive);",
            "ClassificationAuditTest",
            "shortBinaryTables",
            "assertEquals(tp == 0 ? 0 : tp / (double)(tp + fn), m.calculateRecall());",
        ),
        (
            "RingCollection",
            "return (mAtomRingFeatures[atom] & FEATURES_AROMATIC) != 0;",
            "return (mAtomRingFeatures[atom] & FEATURES_DELOCALIZED) != 0;",
            "RingFeatureTest",
            "aromaticSites",
            "assertEquals(z != 6, rc.isAromaticAtom(i));",
        ),
        (
            "StereoIsomerEnumerator",
            "-(mSkipEnantiomers?1:0));",
            "-0);",
            "StereoEnumerationTest",
            "countBoundaries",
            "assertEquals(count, chain(i + 1, true).getStereoIsomerCount());",
        ),
        (
            "conf/BondLengthSet",
            "return mBondStdDev[bond];",
            "return mBondLength[bond];",
            "BondLengthChemistryTest",
            "fallbackAndMutation",
            "assertEquals(uncertainty[i] + uncertainty[j], cache.getStdDev(0));",
        ),
        (
            "com.actelion.research.util.DoubleVec",
            "dNorm = Math.sqrt(dNorm);",
            "dNorm = Math.abs(dNorm);",
            "DoubleVecTest",
            "arithmetic",
            "assertEquals(5, a.getNorm());",
        ),
        (
            "com.actelion.research.util.Angle",
            "return 180.0 * mValue / Math.PI;",
            "return 360.0 * mValue / Math.PI;",
            "AngleNormalizationTest",
            "ordinaryOperations",
            'assertEquals("90.0 degrees", new Angle(Math.PI / 2).toString());',
        ),
        (
            "com.actelion.research.util.LittleEndianDataOutputStream",
            "buffer[3] = (byte) (v >> 24);\n        delegate.write(buffer, 0, 4);",
            "buffer[3] = (byte) (v >> 16);\n        delegate.write(buffer, 0, 4);",
            "LittleEndianStreamTest",
            "mixedRecord",
            "assertArrayEquals(wire, sink.toByteArray()); assertFalse(Arrays.equals",
        ),
        (
            "Molecule",
            "!keepManualMapping || mAtomMapNo[atom] < 0",
            "!keepManualMapping || mAtomMapNo[atom] > 0",
            "AtomPropertyTest",
            "mapsAndMetadata",
            "assertEquals(10, m.getAtomMapNo(0));",
        ),
        (
            "Canonizer",
            "while (maxNo > 0) {",
            "while (maxNo > 1) {",
            "CanonizerApiTest",
            "rankAndMapping",
            "assertEquals(i + 1, Canonizer.getNeededBits(1 << i));",
        ),
        (
            "Molecule3D",
            "return partialCharges[a];",
            "return Math.abs(partialCharges[a]);",
            "Molecule3dPropertiesTest",
            "namesAndConstructors",
            "assertEquals(-0.25, copy.getPartialCharge(0));",
        ),
        (
            "conf/HydrogenAssembler",
            "int count = mMol.getImplicitHydrogens(atom);",
            "int count = Math.max(0, mMol.getImplicitHydrogens(atom) - 1);",
            "HydrogenAssemblyTest",
            "zeroAndOne",
            "assertEquals(placed, p.size(), s);",
        ),
        (
            "NamedSubstituents",
            "return s.toLowerCase().replace(\"-\", \"\");",
            "return s.toLowerCase();",
            "NamedGroupTest",
            "ordinaryCase",
            "assertEquals(\"iPropyl\", identify(\"i-propyl\"));",
        ),
        (
            "descriptor/flexophore/calculator/StructureCalculator",
            "j<maxBonds; j++",
            "j<maxBonds-1; j++",
            "FragmentDistanceTest",
            "pathAndCycle",
            "assertEquals(d <= limit ? d : -1, work[i][j]);",
        ),
        (
            "potentialenergy/BondConstraint",
            "0.5*FORCE_CONSTANT*distTerm*distTerm",
            "FORCE_CONSTANT*distTerm*distTerm",
            "HarmonicBondTest",
            "distanceAndSlope",
            "assertEquals(25 * Math.pow(distance - 1.5, 2),",
        ),
        (
            "potentialenergy/TorsionConstraint",
            "0.5*dihedralTerm*dihedralTerm*FORCE_CONSTANT",
            "0.5*dihedralTerm*FORCE_CONSTANT",
            "TorsionIntervalTest",
            "ordinaryAndReflected",
            "assertEquals(expected, energy(center + offset, center, 20),",
        ),
        (
            "optimization/MCHelper",
            "return Math.sqrt(r);",
            "return r;",
            "MonteCarloPoseTest",
            "rigidMoves",
            "assertEquals(.75, helper.getGyrationRadius(conf));",
        ),
        (
            "optimization/OptimizerLBFGS",
            "if (RMS < minRMS)",
            "if (RMS <= minRMS)",
            "LbfgsBoundaryTest",
            "strictThreshold",
            "assertArrayEquals(new double[] {0}, new OptimizerLBFGS(1, eps).optimize(equal));",
        ),
        (
            "forcefield/mmff/Search",
            "if (findlow && at > min",
            "if (false && at > min",
            "MmffSearchRangeTest",
            "duplicateBoundaries",
            "assertEquals(expected, Search.binary(0, key, lo, hi, low, new Column(v)));",
        ),
        (
            "DepictorTransformation",
            "p.y = p.y * mScaling + mOffsetY;",
            "p.y = p.y * mScaling + mOffsetX;",
            "DepictorViewTest",
            "composition",
            "assertEquals(6, p.y);",
        ),
        (
            "reaction/ReactionArrow",
            "detail.append(\" x2=\\\"\"+mPoint[1].x",
            "detail.append(\" x2=\\\"\"+mPoint[0].x",
            "DrawingObjectTest",
            "wire",
            "assertEquals(s, a.getDescriptor());",
        ),
        (
            "reaction/TransformerRule",
            "(atom2 << 2) + bondOrder",
            "(atom2 << 1) + bondOrder",
            "TransformationTest",
            "changeAndRemove",
            "assertArrayEquals(expected, t.getTransformedBondList(m, 0));",
        ),
        (
            "reaction/ReactionIndexer",
            "addKey(CH_CCSD);",
            "addKey(CH_CCDS);",
            "ReactionIndexTest",
            "orderChanges",
            "assertArrayEquals(expected, actual, index::getFoundKeys);",
        ),
        (
            "io/pdb/mmcif/MMCIFBlock",
            "return mName.equals(name);",
            "return !mName.equals(name);",
            "MmcifEntryTest",
            "nameControls",
            "assertTrue(b.is(\"entry\"));",
        ),
        (
            "com.actelion.research.util.BinaryEncoder",
            "if (mFreeBufferBits < mBitsPerCharacter)",
            "if (mFreeBufferBits == 0)",
            "BinaryCodecTest",
            "knownVectors",
            "assertEquals(\"@@@@@@\" + NL, BinaryEncoder.toString(new int[0], 32));",
        ),
        (
            "com.actelion.research.util.BinaryDecoder",
            "return data;\n\t\t}\n\t}",
            "return mDataBitCount == 8 ? (data ^ 1) : data;\n\t\t}\n\t}",
            "BinaryCodecTest",
            "knownVectors",
            "assertArrayEquals(new byte[] {42}, BinaryDecoder.toBytes(\"@@@@@Rh\", 8));",
        ),
        (
            "hyperspace/BitSetTree",
            "mapToInt(ri -> ri.row)",
            "mapToInt(ri -> ri.row + 1)",
            "FingerprintTreeTest",
            "limitControls",
            "assertArrayEquals(new int[]{11,13},root.filterRows(new long[]{2},2));",
        ),
        (
            "mcs/ListWithIntVec",
            "return overlap;",
            "return !overlap;",
            "FragmentListTest",
            "reuse",
            "assertFalse(c.isOverlap(b));",
        ),
        (
            "mcs/MCS",
            "nBndsMCS/Math.max(nBndsFrag, nBndsMol)",
            "nBndsMCS/(1 + Math.max(nBndsFrag, nBndsMol))",
            "CommonSubstructureTest",
            "chains",
            "assertEquals((double) size / m.getBonds(), c.getScore());",
        ),
        (
            "reaction/SRSearcher",
            "if (mProductSearcher.isFragmentInMolecule())",
            "if (!mProductSearcher.isFragmentInMolecule())",
            "SubreactionTest",
            "modeControls",
            "assertEquals(hit, s.isQueryInReaction(mode), q + \" in \" + t + \" encoded=\" + encoded);",
        ),
        (
            "docking/LigandPose",
            "gradient[2] += coordGrad[3*a+2];",
            "gradient[2] -= coordGrad[3*a+2];",
            "PoseDihedralTest",
            "unitAxis",
            "assertEquals(1, g[2]);",
        ),
        (
            "phesa/pharmacophore/pp/ExitVectorPoint",
            "return connectionID;",
            "return 0;",
            "PharmacophoreVectorTest",
            "exitCopy",
            "assertEquals(label, e.getConnectionID());",
        ),
        (
            "phesaflex/EvaluableFlexibleOverlap",
            "grad[6+b] +=",
            "grad[6+b] -=",
            "FlexibleGeometryTest",
            "unitBond",
            "assertEquals(oracle * (PIN ? length : 1), g[6], 1e-5);",
        ),
        (
            "com.actelion.research.util.datamodel.IntArray",
            "sum+=data[i];",
            "sum-=data[i];",
            "IntegerBufferTest",
            "operations",
            "assertEquals(expected.stream().mapToLong(i -> i).sum(),a.sum());",
        ),
        (
            "org.openmolecules.chem.interaction.rf.RFKnowledgeBase",
            "MIN_DENSITY = 0.01;",
            "MIN_DENSITY = 0.02;",
            "RfDensityGridTest",
            "unsignedBytesAndFloor",
            "assertEquals(.01, map.getDensity(0, 0, 0));",
        ),
        (
            "reaction/mapping/MappingScorer",
            "getBondType(mProduct, pBond) ? 0f : 1f;",
            "getBondType(mProduct, pBond) ? 0f : 2f;",
            "ReactionMappingTest",
            "oxidation",
            "assertEquals(-1f,g.getScore());",
        ),
        (
            "ScaffoldHelper",
            "mol.getConnBondOrder(atom, i) > 1",
            "mol.getConnBondOrder(atom, i) > 2",
            "ScaffoldSelectionTest",
            "ringAndCarbonyl",
            "assertArrayEquals(new boolean[]{false,true,true,true,true,true},findMurckoScaffold(a));",
        ),
        (
            "mcs/SubStructSearchExhaustiveTreeWalker",
            "maxCapacity = MAX_NUM_ATOMS/4;",
            "maxCapacity = MAX_NUM_ATOMS/4 - 1;",
            "TreeWalkTest",
            "capacity",
            "assertEquals(expected, search(w, path(\"C\").build(true), target));",
        ),
        (
            "forcefield/mmff/OutOfPlane",
            "0.5 * c2 * koop * chi * chi",
            "0.25 * c2 * koop * chi * chi",
            "MmffStaticPlaneTest",
            "phenylSubstitutedCarbon",
            "assertEquals(.5 * 143.9325 * k * x * x, term.getEnergy(p), 4e-15, label);",
        ),
        (
            "com.actelion.research.calc.MatrixFunctions",
            "sum += (a[j] * b[j]);",
            "sum -= (a[j] * b[j]);",
            "MatrixFunctionsTest",
            "statistics",
            "assertEquals(1,getCovarianceCentered(m(r(-1,0,1)),m(r(-2,2,0))));",
        ),
        (
            "com.actelion.research.calc.MatrixFunctions",
            "if(similarity>maxSim.getDouble()){",
            "if(similarity>=maxSim.getDouble()){",
            "MatrixFunctionsTest",
            "signedRows",
            "assertEquals(absent ? -1 : first>=second ? 0 : 1,result.getInt());",
        ),
        (
            "descriptor/DescriptorHandlerBinarySkelSpheres",
            "int index= (i / 2) + j;",
            "int index= (i / 2) + j + 1;",
            "BinarySkeletonTest",
            "circularOverlap",
            "assertEquals(Integer.MIN_VALUE, words[0]);",
        ),
        (
            "descriptor/DescriptorHandlerBinarySkelSpheres",
            "double t1 = 0.7;",
            "double t1 = 0.6;",
            "BinarySkeletonTest",
            "ordinary",
            "assertEquals((float)transformed, handler.getSimilarity(a,b));",
        ),
        (
            "chemicalspaces/synthon/SynthonReactor",
            "k.cross(v).scale(Math.sin(theta))",
            "v.cross(k).scale(Math.sin(theta))",
            "SynthonAssemblyTest",
            "rotation",
            "assertArrayEquals(new double[] {x, y, z}, new double[] {c.x, c.y, c.z}, EPS);",
        ),
        (
            "phesa/pharmacophore/PPTriangleCreator",
            "SIDE_LENGTH_CUTOFF = 2.5;",
            "SIDE_LENGTH_CUTOFF = 2.4;",
            "PharmacophoreTriangleTest",
            "limitsAndLabels",
            "assertTrue(triangles(points).isEmpty());",
        ),
        (
            "phesa/pharmacophore/PPTriangleMatcher",
            "transform,refConformerId,conformerId",
            "transform,conformerId,refConformerId",
            "PharmacophoreTriangleTest",
            "limitsAndLabels",
            "assertEquals(7, result.getRefConformerIndex());",
        ),
        (
            "io/CDXParser",
            "return StereoMolecule.cBondTypeDouble;",
            "return StereoMolecule.cBondTypeSingle;",
            "CdxBondOrderTest",
            "commonOrders",
            'assertEquals(TYPES[i],parse(""+i).getBondType(0));',
        ),
        (
            "com.actelion.research.gui.clipboard.external.ChemDrawCDX",
            "btype = 4;",
            "btype = 2;",
            "CdxBondOrderTest",
            "commonOrders",
            "assertEquals(1<<(i-1),written(24,i));",
        ),
        (
            "phesa/PheSAAlignment",
            "double s = Math.sin(theta);",
            "double s = -Math.sin(theta);",
            "ShapePoseTest",
            "rotationControls",
            "assertArrayEquals(target, xyz(v(2, -1, 4).rotate(f)), 1e-12);",
        ),
        (
            "org.machinelearning.svm.libsvm.svm",
            "sum -= model.rho[0];",
            "sum += model.rho[0];",
            "LinearSvmTest",
            "epsilonTube",
            "assertEquals(intercept + slope*x, predicted, 0.0);",
        ),
        (
            "org.machinelearning.svm.libsvm.svm",
            "if(dec_values[p] > 0)",
            "if(dec_values[p] >= 0)",
            "LinearSvmTest",
            "sparseMargin",
            "assertEquals(expected, svm.svm_predict_values(model,input,value));",
        ),
        (
            "RingHelper",
            "Collections.reverse(liRing);",
            "/* retained shortest first */",
            "RingOrderTest",
            "joinedCycles",
            "assertEquals(Math.max(n,m), rings.getLargestRingSize());",
        ),
        (
            "phesa/EvaluableOverlap",
            "grad[i] = (1.0-ppWeight)*atomGrad[i]",
            "grad[i] = (ppWeight-1.0)*atomGrad[i]",
            "RigidOverlapTest",
            "cutoffAndState",
            "assertEquals(-width * r * score, g[3], 1e-12);",
        ),
        (
            "smile.sort.QuickSelect",
            "public static float q3(float[] a) {\n        int k = 3 * a.length / 4;",
            "public static float q3(float[] a) {\n        int k = a.length / 4;",
            "ArrayContractsTest",
            "orderStatistics",
            "assertEquals(h,Math.q3(f.clone()));",
        ),
        (
            "smile.math.Math",
            "return (KullbackLeiblerDivergence(x, m) + KullbackLeiblerDivergence(y, m)) / 2;",
            "return (KullbackLeiblerDivergence(x, m) + KullbackLeiblerDivergence(y, m)) / 4;",
            "DivergenceTest",
            "missingMass",
            "assertEquals(LN2,Math.JensenShannonDivergence(p,q),EPS);",
        ),
        (
            "forcefield/mmff/table/Torsion",
            "-Math.sqrt(W[0] * W[1])",
            "Math.sqrt(W[0] * W[1])",
            "MmffEmpiricalTorsionTest",
            "activeTerms",
            "assertEquals(p.v2, term.v2, 2e-14, p.smiles);",
        ),
        (
            "SVGDepictor",
            "int r = DEFAULT_ELEM_WIDTH;",
            "int r = DEFAULT_ELEM_WIDTH / 2;",
            "SvgSemanticsTest",
            "overlays",
            'assertEquals(SVGDepictor.DEFAULT_ELEM_WIDTH, coord(circle, "r"));',
        ),
        (
            "IsomericSmilesCreator",
            "builder.append(mapNo);",
            "builder.append(mapNo + 1);",
            "ReactionSmilesTest",
            "stereoExchange",
            'assertTrue(found >= 0, "map " + map);',
        ),
        (
            "mcs/MCSFast",
            "nAtmsMCS/Math.max(nAtmsFrag, nAtmsMol)",
            "nAtmsMCS/Math.min(nAtmsFrag, nAtmsMol)",
            "FastMcsTest",
            "reuse",
            'assertEquals(2.0/3, search.getScore()); search.set(chain("CCCC"), chain("NCN"));',
        ),
        (
            "forcefield/mmff/type/Charge",
            "-1.0 / nNitrogensIn5Ring",
            "-1.0",
            "MmffAromaticResonanceTest",
            "ringIdentity",
            "assertArrayEquals(new double[] {0, 0, -.5, 0, 0, -.5, 0, 0}, Charge.getFormalCharges(m));",
        ),
        (
            "shredder/FragmentGenerator",
            "(cardinality+1) <= mMaxSize",
            "(cardinality+1) < mMaxSize",
            "ShredderTest",
            "connectedSets",
            "assertEquals( connected(adjacent, 2, 5),",
        ),
        (
            "org.openmolecules.chem.conf.gen.TorsionSetStrategyRandom",
            "MAX_TRIES_FOR_NEW = 64",
            "MAX_TRIES_FOR_NEW = 63",
            "UniformReturnTest",
            "lastChance",
            "assertEquals(9, observed(24061));",
        ),
        (
            "org.openmolecules.chem.conf.gen.TorsionSetStrategyRandom",
            "MAX_TRIES_FOR_NEW = 64",
            "MAX_TRIES_FOR_NEW = 65",
            "UniformReturnTest",
            "noExtraDraw",
            "assertEquals(8, observed(22578));",
        ),
        (
            "org.openmolecules.chem.conf.gen.BaseConformer",
            "if (random <= sum)",
            "if (random < sum)",
            "WeightedDrawTest",
            "endpointPolicy",
            "assertEquals(0, b.getLikelyRandomTorsionIndex(1, first, 0));",
        ),
        (
            "org.openmolecules.chem.conf.gen.BaseConformer",
            "progress/mTorsion[bondIndex].length",
            "progress/(1 + mTorsion[bondIndex].length)",
            "WeightedDrawTest",
            "interpolation",
            'assertArrayEquals(new int[] {side, bins - 2 * side, side}, actual, "step " + step);',
        ),
        (
            "forcefield/mmff/StretchBend",
            "|| Math.abs(bend.kba_kji) > 0.0001",
            "&& Math.abs(bend.kba_kji) > 0.0001",
            "MmffStretchBendAuditTest",
            "oneTermPerNonzeroAngle",
            "assertTrue(expected.isEmpty(), () -> smiles + \" \" + expected);",
        ),
        (
            "forcefield/mmff/type/Charge",
            "q0 += fcharges[nbr] / (2.0 * mol.getAllConnAtoms(nbr));",
            "q0 += fcharges[nbr] / mol.getAllConnAtoms(nbr);",
            "ChargeAssignmentTest",
            "oxyanions",
            "assertArrayEquals(expected, q, 1e-12, s.smiles);",
        ),
        (
            "prediction/TotalSurfaceAreaPredictor",
            "return psa / (psa + npsa);",
            "return Math.max(0f, psa / (psa + npsa));",
            "SurfaceIncrementTest",
            "signedRegression",
            "assertEquals(-7.62 / total, model.assessRelativePolarSurfaceArea(m), 1e-8);",
        ),
        (
            "com.actelion.research.calc.regression.linear.pls.SimPLS",
            "B = B.plus(tmp);\n            Matrix Yhat = Xtrain.multiply(B);",
            "B = tmp;\n            Matrix Yhat = Xtrain.multiply(B);",
            "LatentScoreTest",
            "orthogonalScores",
            "assertEquals(1,scores.get(0,1),EPS);",
        ),
        (
            "smile.regression.NeuralNetwork",
            "lower.error[i] = (1-(out*out))*err;",
            "lower.error[i] = (1-out)*err;",
            "NeuralLearningTest",
            "numericalGradient",
            "assertEquals(expected, (w[k] - v) * 4, 2e-9);",
        ),
        (
            "smile.regression.RegressionTree",
            "if (x[splitFeature] <= splitValue) {",
            "if (x[splitFeature] < splitValue) {",
            "TreeSplitTest",
            "dense",
            "assertArrayEquals( new double[] {2, 2, 10.5, 10.5}, model.predict(new double[][] {{-100}, {3.5}, {Math.nextUp(3.5)}, {100}}));",
        ),
        (
            "smile.stat.distribution.GaussianDistribution",
            "sd = Math.sqrt(sd / alpha);",
            "sd = Math.sqrt(sd);",
            "GaussianLawTest",
            "weightedFit",
            "assertEquals(Math.sqrt(3), half.distribution.sd());",
        ),
        (
            "smile.stat.distribution.Mixture",
            "return logLikelihood - 0.5 * npara() * Math.log(n);",
            "return logLikelihood - 0.5 * (npara() - 1) * Math.log(n);",
            "MixtureLawTest",
            "ordinaryScore",
            "assertEquals(ll - 2.5 * Math.log(2), m.bic(new double[] {0, 0}), 2e-15);",
        ),
        (
            "ugly/NastyFunctionDetector",
            "if (halogenes > 2)",
            "if (halogenes >= 2)",
            "AlertCatalogTest",
            "haloThreshold",
            'assertEquals(expected, Arrays.asList(names).contains("polyhalo aromatic ring"), tag);',
        ),
        (
            "ugly/PainsDetector",
            "painsList.add(PAINS[i][1]);",
            "painsList.add(PAINS[i][0]);",
            "AlertCatalogTest",
            "adjacentHydroxyls",
            'assertEquals( expected, Arrays.asList(names).contains("catechol_A(92)"),',
        ),
        (
            "com.actelion.research.util.concurrent.AtomicFloat",
            "bits.compareAndSet(floatToIntBits(expect),",
            "bits.compareAndSet(expect == 0f ? 0 : floatToIntBits(expect),",
            "AtomicFloatTest",
            "exchange",
            "assertEquals(equal, cell.compareAndSet(a, 2f));",
        ),
        (
            "com.actelion.research.util.concurrent.AtomicFloat",
            "return (long) get();",
            "return (int) get();",
            "AtomicFloatTest",
            "numericViews",
            "assertEquals(longs[i], cell.longValue());",
        ),
        (
            "forcefield/mmff/PeriodicTable",
            "ano >= 21 && ano <= 30",
            "ano >= 21 && ano < 30",
            "BoundaryAuditTest",
            "parameterRows",
            "assertEquals(block[2], PeriodicTable.rowtm(z));",
        ),
        (
            "smile.regression.RandomForest",
            "error = Math.sqrt(error / m);\n        }",
            "error = Math.sqrt(error / m);\n        } else error = Double.NaN;",
            "ForestCompositionTest",
            "completeSampleWithoutSplit",
            "assertEquals(0, full.error());",
        ),
        (
            "smile.math.Math",
            "public static double squaredDistance(double[] x, double[] y) {\n        if (x.length != y.length) {\n            throw new IllegalArgumentException(\"Input vector sizes are different.\");\n        }\n\n        double sum = 0.0;\n        for (int i = 0; i < x.length; i++) {",
            "public static double squaredDistance(double[] x, double[] y) {\n        if (x.length != y.length) {\n            throw new IllegalArgumentException(\"Input vector sizes are different.\");\n        }\n\n        double sum = 0.0;\n        for (int i = 0; i + 1 < x.length; i++) {",
            "ArithmeticTest",
            "denseSquares",
            "assertEquals((double)expected, Math.squaredDistance(x, y));",
        ),
        (
            "phesa/pharmacophore/pp/PPGaussian",
            "return getSimilarity(ppGauss2, ppGauss2.getPharmacophorePoint().getDirectionality());",
            "return getSimilarity(ppGauss2, pp.getDirectionality());",
            "PharmacophoreVectorTest",
            "intrinsicSimilarity",
            "assertEquals(expected, probes[i].getSimilarity(probes[j]), EPS);",
        ),
        (
            "mcs/ListWithIntVec",
            "return iv.equals(iv2);",
            "return iv.getBitsSet() == iv2.getBitsSet();",
            "FragmentListTest",
            "equalSelections",
            "assertEquals(i == j, up[i].equals(down[j]));",
        ),
        (
            "com.actelion.research.util.datamodel.IntVec",
            "return equal((IntVec)o);",
            "return size() == ((IntVec)o).size();",
            "IntWordsTest",
            "equalSequences",
            "assertEquals(i == j, copy.equals(all.get(j)));",
        ),
        (
            "phesa/pharmacophore/pp/ChargePoint",
            "center = new Coordinates(cP.center);",
            "center = cP.center;",
            "PharmacophoreVectorTest",
            "chargeCopyMapping",
            "assertNotSame(copy.getCenter(), source.getCenter());",
        ),
        (
            "smile.regression.RandomForest",
            "this(attributes, x, y, ntrees, maxNodes, 5);",
            "this(attributes, x, y, maxNodes, ntrees, 5);",
            "ForestCompositionTest",
            "explicitNodeLimit",
            "assertEquals(3, forest.size());",
        ),
        (
            "io/pdb/calc/BondOrderCalculator",
            "deviation -= GUANIDINE_AROM_NEIGHBOUR_BONUS;",
            "deviation += GUANIDINE_AROM_NEIGHBOUR_BONUS;",
            "PdbBondGeometryTest",
            "guanidinePreference",
            "assertEquals(i == preferred ? 2 : 1, m.getBondOrder(m.getBond(center, nitrogen[i])));",
        ),
        (
            "reaction/mapping/ReactionCenterMapper",
            "if (mVetoMatrix != null) {",
            "if (false) {",
            "ReactionMappingTest",
            "forbiddenCenterPairs",
            "assertTrue(allowed(mask, x, y));",
        ),
        (
            "SmilesAtomParser",
            "return max > min;",
            "return max >= min;",
            "SmilesByteTest",
            "rangeWarnings",
            "assertEquals(expectedWarning, parser.getSmartsWarning());",
        ),
        (
            "IsomericSmilesCreator",
            "return sa2.isOpeningClosureTo(atom1);",
            "return !sa2.isOpeningClosureTo(atom1);",
            "SmilesByteTest",
            "exocyclicClosure",
            "assertEquals(signs.charAt(1), signs.charAt(2), output);",
        ),
        (
            "com.actelion.research.util.NumericalRecipes",
            "s /= w[j];",
            "s *= w[j];",
            "SingularColumnTest",
            "independentColumns",
            "assertArrayEquals(answer, x, EPS);",
        ),
        (
            "io/pdb/calc/BondOrderCalculator",
            "CHINONE_CONVERSION_MINIMUM_SCORE = 0.02;",
            "CHINONE_CONVERSION_MINIMUM_SCORE = Double.MAX_VALUE;",
            "PdbBondGeometryTest",
            "quinonePaths",
            "assertEquals(oxidized ? 2 : 1, m.getBondOrder(bond));",
        ),
        (
            "com.actelion.research.util.Base64",
            "flushBase64();\n\n            // 2. Actually close the stream",
            "// 2. Actually close the stream",
            "Base64TransportTest",
            "partialGroups",
            "assertEquals(\"Zg==:aZm8=eA==\", bytes.toString(US_ASCII));",
        ),
        (
            "Canonizer",
            "cipRank[atom] = 2;",
            "cipRank[atom] = 0;",
            "SpiroPriorityTest",
            "spiroClasses",
            "assertEquals(label, m.getAtomCIPParity(0), s);",
        ),
        (
            "Canonizer",
            "for (int j=1; j<mMol.getConnBondOrder(currentAtom, i); j++)",
            "for (int j=2; j<mMol.getConnBondOrder(currentAtom, i); j++)",
            "ReactionPriorityShiftTest",
            "tetrahedral",
            "assertEquals(invert ^ oxidized ? cAtomCIPParitySorP : cAtomCIPParityRorM, m.getAtomCIPParity(ix[0]));",
        ),
        (
            "Canonizer",
            "return (i1 > i2) ? 1 : -1;",
            "return (i1 < i2) ? 1 : -1;",
            "ReactionPriorityShiftTest",
            "alkene",
            "assertEquals(invert ^ oxidized ? cBondCIPParityZorM : cBondCIPParityEorP, m.getBondCIPParity(bond));",
        ),
        (
            "reaction/ReactionClassifier",
            "bndIndex[bi] |= connLength;",
            "bndIndex[bi] |= connLength - 1;",
            "ClassifierCarbonTest",
            "electrocycles",
            "assertEquals(16 + n, word >>> 27);",
        ),
        (
            "reaction/ReactionClassifier",
            "if (ringClosure)",
            "if (!ringClosure)",
            "ClassifierCarbonTest",
            "electrocycles",
            "assertEquals((opening ? \"EF\" : \"AC\") + \"'\".repeat(n / 2 - 1), s[1]);",
        ),
        (
            "reaction/ReactionClassifier",
            "mResult.mRearStrandLen[strnd] = strLngth[strnd];",
            "mResult.mRearStrandLen[strnd] = strLngth[strnd] - 1;",
            "CopeClassificationTest",
            "allylStrands",
            "assertEquals(expected, rows.get(index++));",
        ),
        (
            "CanonizerMesoHelper",
            "secondAnchorFound = true;",
            "secondAnchorFound = false;",
            "MesoAnchorTest",
            "anchoredGroups",
            "assertEquals(expected, decoded(m, n, type), \"word \" + word);",
        ),
        (
            "CanonizerMesoHelper",
            "\t\tchainExtentionFound = true;",
            "\t\tchainExtentionFound = false;",
            "MesoAnchorTest",
            "anchoredGroups",
            "assertEquals(expected, decoded(m, n, type), \"word \" + word);",
        ),
        (
            "mcs/RunBondVector2IdCode",
            "continue;",
            "break;",
            "FragmentArrivalTest",
            "intermittentProducer",
            "assertEquals(size, output.sizePipe());",
        ),
        (
            "com.actelion.research.gui.table.ChemistryCellRenderer",
            "mIsEnabled ? 0 : Color.GRAY.getRGB()",
            "0",
            "ChemistryCellTest",
            "listAndTable",
            "assertEquals(0, disabledRed[0]);",
        ),
        (
            "com.actelion.research.calc.SimilarityMulticore",
            "maSimilarity.set(indexX, indexY, sc);",
            "maSimilarity.set(indexX, indexY, 0);",
            "SimilarityDrainTest",
            "lastItem",
            "assertEquals((double) 0.6f, engine.getSimilarityMatrix().get(0, 0));",
        ),
        (
            "docking/receptorpharmacophore/NegativeReceptorImage",
            "centroid[1], centroid[2]), functionality);",
            "centroid[1], centroid[2]), IPharmacophorePoint.Functionality.ACCEPTOR);",
            "PolarImageTest",
            "complementarySites",
            "assertEquals(DONOR.getIndex(), frame.verify(Site.NITRILE, true));",
        ),
        (
            "optimization/MCHelper",
            "int bond = mcsRotBondIndeces[random.nextInt(mcsRotBondIndeces.length)];",
            "int bond = random.nextInt(mcsRotBondIndeces.length);",
            "ConstrainedPoseTest",
            "mixedOrder",
            "assertEquals(0, error, EPS);",
        ),
        (
            "forcefield/mmff/OutOfPlane",
            "(rji.x - rjk.x*cosTheta) * term2",
            "rji.x * term2",
            "MmffPlaneAtlasTest",
            "obliqueGradients",
            "assertEquals(expected, g[j] - .125, 3e-8, s.label());",
        ),
        (
            "Molecule",
            "mValidHelperArrays &= (mAtomicNo[atom] == 1) ? cHelperNone : cHelperRings;",
            "if (mAtomicNo[atom] == 1) mValidHelperArrays = cHelperNone;",
            "AlditolTest",
            "terminalCarbon",
            "assertEquals(count, m.getStereoCenterCount());",
        ),
        (
            "smile.math.matrix.ATA",
            "AtA.ax(x, y);",
            "AtA.ax(x, y); y[0] += 1;",
            "GramOperatorTest",
            "products",
            "assertArrayEquals(expected, y, 0.0);",
        ),
        (
            "SmilesParser",
            "parity.addNeighbor(baseAtom[bracketLevel], ringClosurePosition[number], false);",
            "parity.addNeighbor(baseAtom[bracketLevel], position - 1, false);",
            "RingMethineTest",
            "openingClosingAndInitialHydrogen",
            "assertEquals(expected, m.getAtomCIPParity(ix[0]));",
        ),
        (
            "com.actelion.research.calc.regression.svm.SVMRegression",
            "getParameter().setGamma(gamma);",
            "getParameter().setGamma(gamma * 2);",
            "CubeSvrTest",
            "predictions",
            "assertTrue(worst < TOL,",
        ),
        (
            "Canonizer",
            "if (pseudoParitiesInGroup == 1)",
            "if (pseudoParitiesInGroup <= 2)",
            "RootedRingTest",
            "axisParities",
            "else assertTrue(p == cAtomParity1 || p == cAtomParity2);",
        ),
        (
            "forcefield/mmff/VanDerWaals",
            ": table.vdws.b*",
            ": 0.0*",
            "VdwMixingTest",
            "methaneFirst",
            "assertEquals(R[k], term.rstar_ij, 2e-14);",
        ),
        (
            "conf/TorsionDB",
            "ti.frequency[frequency.length-i-1]",
            "ti.frequency[i]",
            "NaturalInverseTest",
            "missingOrientations",
            "assertEquals(site[1], r.getDefaultFrequencies()[k]);",
        ),
        (
            "forcefield/mmff/ForceFieldMMFF94",
            "mGrad[3*mappedIndex] = 0.0;",
            "mGrad[3*mappedIndex+1] = 0.0;",
            "ClampedWaterTest",
            "shiftedAngle",
            "assertEquals(p[i], q[i], 0);",
        ),
        (
            "reaction/ReactionEncoder",
            "if ((mode & INCLUDE_MAPPING) != 0",
            "if ((mode & INCLUDE_MAPPING) != 0 && mode != INCLUDE_MAPPING",
            "BridgeheadTest",
            "bothEnds",
            'assertTrue(a < 8, "missing map " + map[i]);',
        ),
        (
            "docking/scoring/ChemPLP",
            "METAL_OPTIMAL_DIST = 2.2;",
            "METAL_OPTIMAL_DIST = 3.2;",
            "ZincShellTest",
            "vacancy",
            'assertEquals(expected, pose.getContributions().get("METAL"), 1e-12);',
        ),
        (
            "IsomericSmilesCreator",
            "if (connAtom < parentSA.parent)",
            "if (connAtom > parentSA.parent)",
            "BranchedAlkeneTest",
            "exchange",
            'assertEquals(e ? cBondCIPParityEorP : cBondCIPParityZorM, m.getBondCIPParity(b));',
        ),
        (
            "SmilesParser",
            "paritiesFound = true;",
            "paritiesFound = true; mMol.setBondType(refBond[1], Molecule.cBondTypeSingle); mMol.ensureHelperArrays(Molecule.cHelperRings);",
            "ConjugatedDirectionTest",
            "sharedDirection",
            'assertEquals(sameMarks ^ adjacent ? cBondParityEor1 : cBondParityZor2, m.getBondParity(b));',
        ),
        (
            "SmilesParser",
            "if (mNeighbourList.get(j).mPosition > mNeighbourList.get(i).mPosition)",
            "if (false)",
            "FourLigandTest",
            "ringToken",
            "assertEquals(expected, m.getAtomParity(center));",
        ),
        (
            "reaction/FunctionalGroupClassifier",
            "return 0x0285;",
            "return 0x0284;",
            "CarbonylFamilyTest",
            "twoArms",
            "assertEquals(expected, chosen, text);",
        ),
        (
            "coords/InventorTemplate",
            "mAVBL = mFragment.getAverageBondLength();",
            "mAVBL = 2.0 * mFragment.getAverageBondLength();",
            "InventorCageTest",
            "unitScaleAndIsolation",
            "assertEquals(m.getAtomX(i) / scale, t.getNormalizedAtomX(i), 1e-12);",
        ),
        (
            "ExtendedMolecule",
            "bridgeAtomCount <= 6",
            "bridgeAtomCount <= 5",
            "NitrogenCageTest",
            "pathLimits",
            "assertEquals(allowed, m.isPyramidalBridgeHead(n));",
        ),
        (
            "com.actelion.research.calc.regression.linear.pls.boxcox.PLSBoxCoxY",
            "return YHatTestRe;",
            "return YHatTest;",
            "RegressionParameterTest",
            "transformedBatch",
            "assertEquals(exact[i], out.get(i, 0), 1e-12);",
        ),
        (
            "com.actelion.research.calc.VectorSOM",
            "Math.sqrt(mStandardDeviation[i]/(double)mController.getInputVectorCount())",
            "Math.sqrt(mStandardDeviation[i]/(double)(mController.getInputVectorCount()-1))",
            "SomPersistenceTest",
            "populationScales",
            "assertArrayEquals(expected, normalized);",
        ),
        (
            "optimization/Lnsrch",
            "final double STPMAX = .1;",
            "final double STPMAX = .11;",
            "LineProtocolTest",
            "bounds",
            "assertEquals(List.of(sign * .1), longStep.steps);",
        ),
        (
            "mcs/SubStructSearchExhaustiveTreeWalker",
            "final int ringClosures = possMapFrag2MolNext.getRingClosures();",
            "final int ringClosures = 0;",
            "MappingNodeTest",
            "ringThenPath",
            "assertEquals(all.isEmpty() ? 0 : 1, found);",
        ),
        (
            "reaction/CommonSubGraphHelper",
            "\n" + " " * 24 + "if (max < na)",
            "\n" + " " * 24 + "if (max <= na)",
            "ReactionOverlapTest",
            "tiesAndEmptySides",
            "assertEquals(new Match(0, 1, a), check(List.of(a, b), List.of(b, a)));",
        ),
        (
            "Canonizer",
            "return rank > p.rank ? -1 : 1;",
            "return rank < p.rank ? -1 : 1;",
            "IdentityOrderTest",
            "parityPriority",
            "assertEquals(expected, Integer.signum(IdentityOrderAccess.compare(a, b)));",
        ),
        (
            "reaction/mapping/RootAtomPairSource",
            "this.productAtom < pair.productAtom ? -1",
            "this.productAtom < pair.productAtom ? 1",
            "IncomingRecordTest",
            "pairOrder",
            "assertEquals(expected, Integer.signum(IncomingAccess.compare(a, b, c, d)));",
        ),
        (
            "Canonizer",
            "rankObject[parent].parentRank = graphRank[parentIndex];",
            "rankObject[parent].parentRank = -graphRank[parentIndex];",
            "ThirdSphereTest",
            "higherParentFirst",
            "assertEquals(cAtomCIPParitySorP, example.getAtomCIPParity(1));",
        ),
        (
            "TautomerHelper",
            "new IntArrayComparator().compare(encoding, o.encoding)",
            "new IntArrayComparator().compare(o.encoding, encoding)",
            "TautomerSequenceTest",
            "allAlignments",
            "if (n > 0) assertEquals(-1, compare(offset, previous, current));",
        ),
        (
            "reaction/mapping/ReactionCenterMapper",
            "if (!veto) {",
            "if (true) {",
            "CenterAssignmentTest",
            "vetoLeavesNoPermutation",
            "assertEquals(-1e10f, center.completeAndScoreMapping());",
        ),
    ]


def qualified_owner(owner):
    if owner.startswith(("com.actelion.research.", "org.openmolecules.chem.", "org.machinelearning.", "smile.")):
        return owner
    return "com.actelion.research.chem." + owner.replace("/", ".")


def source_path(owner):
    return up / "src/main/java" / (qualified_owner(owner).replace(".", "/") + ".java")


def domains():
    changes = domain_specs()
    workers = int(os.environ.get("OCL_MUTATION_JOBS", "1"))
    require(1 <= workers <= 8, "OCL_MUTATION_JOBS must be in 1..8")
    with tempfile.TemporaryDirectory() as build:
        cp = compile_witnesses(changes, build)
        # Each worker owns its scratch directory and both JVMs. Consume in
        # specification order to make the report independent of scheduling.
        with ThreadPoolExecutor(max_workers=workers) as pool:
            jobs = [pool.submit(domain_mutant, cp, *spec) for spec in changes]
            measured = []
            for job in jobs:
                record = job.result()
                measured.append(record)
                print("killed", record["owner"], record["test"])
    write(local / "domain-mutations.json", dict(jar=sha(jar), killed=measured))


def domain_mutant(cp, owner, old, new, suite, method, assertion):
    test_id = suite + "." + method
    line = assertion_line(suite, assertion)
    base = source_path(owner)
    src = base.read_text()
    require(
        src.count(old) == 1 and old != new, "mutation precondition " + owner
    )
    with tempfile.TemporaryDirectory() as tmp:
        mutant = Path(tmp) / base.name
        mutant.write_text(src.replace(old, new))
        args = ["Witness", owner + ":" + test_id, suite, str(line)]
        run(
            "java",
            "-ea",
            *drawing_flags,
            "-cp",
            cp,
            *args,
            jar.resolve(),
            cwd=pilot,
            timeout=40,
        )
        run(
            "javac",
            "-proc:none",
            "-Xlint:-options",
            "--release",
            "8",
            "-classpath",
            jar,
            "-d",
            tmp,
            mutant,
            timeout=60,
        )
        result = output(
            "java",
            "-ea",
            *drawing_flags,
            "-cp",
            tmp + os.pathsep + cp,
            *args,
            tmp,
            "mutant",
            cwd=pilot,
            timeout=40,
        )
        # XmlReader prints one line per document. The reader stops at the
        # second XML example, the writer before the third pair of documents.
        prefix = ""
        if test_id == "CdxBondOrderTest.commonOrders":
            documents = {
                "io/CDXParser": 3,
                "com.actelion.research.gui.clipboard.external.ChemDrawCDX": 4,
            }[owner]
            prefix = "Using JAXP/SAX XML parser.\n" * documents
        if owner == "smile.math.matrix.ATA":
            prefix = (
                "smile-netlib module is not available in the classpath. "
                "Pure Java matrix library will be employed.\n"
            )
        require(result == prefix + "caught", "unverified failure " + test_id)
        return dict(
            owner=owner, mutated=sha(mutant), test=test_id, assertion=assertion
        )


def assertion_line(suite, assertion):
    source = (pilot / "src/test/java" / (suite + ".java")).read_text()
    # Resolve the assertion at run time. Avoid baking in offsets from test files.
    pattern = r"\s+".join(re.escape(word) for word in assertion.split())
    matches = list(re.finditer(pattern, source))
    require(
        len(matches) == 1, "ambiguous or missing assertion " + suite + " " + assertion
    )
    return 1 + source.count("\n", 0, matches[0].start())


def compile_witnesses(changes, build):
    # Compile a closed set of calls once. Each call still runs in its own JVM.
    witness = Path(build) / "Witness.java"
    # Different mutations can share a test. Emit its dispatch case once.
    calls = []
    for owner, _, _, suite, method, _ in changes:
        cls = qualified_owner(owner)
        calls.append(
            f'case "{owner}:{suite}.{method}": verifyOrigin("{cls}", args[3]); '
            f"new {suite}().{method}(); break;"
        )
    witness.write_text(
        """
import java.nio.file.Path;
import org.opentest4j.AssertionFailedError;

class Witness {
  static void verifyOrigin(String name, String expected) throws Exception {
    // A package-private implementation may sit behind a public interface.
    Class<?> target = Class.forName(name, false, Witness.class.getClassLoader());
    var actual = Path.of(target.getProtectionDomain().getCodeSource().getLocation().toURI());
    if (!actual.toRealPath().equals(Path.of(expected).toRealPath()))
      throw new AssertionError("wrong source for " + target.getName());
  }

  public static void main(String[] args) throws Exception {
    boolean mutant = args.length == 5 && args[4].equals("mutant");
    try {
      switch (args[0]) {
        %s
        default: throw new AssertionError("unknown witness");
      }
    } catch (AssertionFailedError err) {
      if (!mutant || err.getCause() != null) throw err;
      for (StackTraceElement frame : err.getStackTrace()) {
        if (frame.getClassName().equals(args[1])) {
          if (frame.getLineNumber() != Integer.parseInt(args[2])) throw err;
          System.out.println("caught");
          return;
        }
      }
      throw err;
    }
    if (mutant) throw new AssertionError("survived " + args[0]);
  }
}
"""
        % "\n        ".join(dict.fromkeys(calls))
    )
    cp = os.pathsep.join(
        [
            build,
            str((pilot / "target/test-classes").resolve()),
            *(str(Path(p).resolve()) for p in java("Witness")[-2].split(os.pathsep)),
        ]
    )
    run("javac", "-proc:none", "-cp", cp, "-d", build, witness, timeout=60)
    return cp
