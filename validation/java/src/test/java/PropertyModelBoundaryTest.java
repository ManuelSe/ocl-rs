import static com.actelion.research.chem.AtomTypeCalculator.*;
import static com.actelion.research.chem.prediction.MolecularPropertyHelper.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.flexophore.generator.AtomTypeMap;
import com.actelion.research.chem.prediction.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.text.DecimalFormat;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.Isolated;

@Isolated
class PropertyModelBoundaryTest {
  private static StereoMolecule molecule(String smiles) {
    return new SmilesParser().parseMolecule(smiles);
  }

  @Test
  void compactAndTabularTypes() throws Exception {
    StereoMolecule m = molecule("CO");
    long carbon = 2L | (0x14L << 15);
    assertEquals(carbon, getAtomType(m, 0));
    assertEquals("Carbon", getAtomicNoCodeString(2));
    assertEquals("Oxygen", getAtomicNoCodeString(4));
    assertEquals("Small Hetero", getSimpleAtomicNoCodeString(5));
    String format = "Carbon:Rc0Rs0 -{Oxygen:N1}";
    assertEquals(format, AtomTypeCalculator.toString(carbon));
    assertEquals(format, AtomTypeCalculator.toString(carbon, cPropertiesAll));
    long simplified = 2L | (0x15L << 15);
    assertEquals(simplified, getAtomType(m, 0, cPropertiesForSolubility));
    assertEquals(
        "Carbon: -{Small Hetero:}",
        AtomTypeCalculator.toString(simplified, cPropertiesForSolubility));
    String header =
        "AtomicNo-Code\tRingsize\tAromatic\tAllylic\tStabilized\tCharged\tAmpholytic\tRingCount";
    for (int i = 1; i <= 4; i++)
      for (String field :
          List.of(
              "BondType",
              "AtomType",
              "MoreNeighbours",
              "IsSmallRingMember",
              "IsAromatic",
              "IsStabilized")) header += "\tConn" + field + i;
    assertEquals(header, getHeaderString(cPropertiesAll));
    String base = "Carbon\t0\tno\tno\tno\tno\tno\t0";
    assertEquals(base + "\t1\tOxygen\t0\tno\tno\tno", getTypeString(carbon, cPropertiesAll));
    assertEquals(
        base + "\t1\tCarbon\t0\tno\tno\tno".repeat(4),
        getTypeString(getAtomType(molecule("CC(C)(C)C"), 1), cPropertiesAll));
    assertEquals(
        "Carbon:Rc1Rs6Ar *{Carbon:N2RiAr} *{Carbon:N2RiAr}",
        AtomTypeCalculator.toString(getAtomType(molecule("c1ccccc1"), 0)));

    PrintStream saved = System.out;
    ByteArrayOutputStream out = new ByteArrayOutputStream();
    try (PrintStream capture = new PrintStream(out, true, StandardCharsets.UTF_8)) {
      System.setOut(capture);
      printAtomType(m, 0);
      printAtomType(carbon);
      AtomTypeMap.main(new String[0]);
    } finally {
      System.setOut(saved);
    }
    assertEquals(
        List.of(format, format, "Done for 107 atom types"),
        out.toString(StandardCharsets.UTF_8).lines().toList());
  }

  @Test
  void pairVocabulary() throws IOException {
    String path = "/resources/interactionstatistics/InteractionStatistics.txt";
    Set<Integer> types = new HashSet<>();
    try (BufferedReader reader =
        new BufferedReader(
            new InputStreamReader(
                Objects.requireNonNull(getClass().getResourceAsStream(path)),
                StandardCharsets.US_ASCII))) {
      for (String line; (line = reader.readLine()) != null; ) {
        if (line.isBlank()) continue;
        long pair = Long.parseLong(line.substring(0, line.indexOf(' ')));
        types.add((int) (pair >>> 32));
        types.add((int) pair);
      }
    }
    assertEquals(107, types.size());
    AtomTypeMap map = AtomTypeMap.getInstance();
    assertSame(map, AtomTypeMap.getInstance());
    for (int i = 0; i < 107; i++) {
      int type = map.getAtomType(i);
      assertTrue(types.remove(type));
      assertEquals(i, map.getIndex(type));
    }
    assertTrue(types.isEmpty());
    assertThrows(NullPointerException.class, () -> map.getIndex(-1));
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> map.getAtomType(107));
  }

  @Test
  void propertyWindows() {
    String[] ranges = {
      "molweight::400",
      "nonHAtoms::25",
      "cLogP::4",
      "cLogS:-4:",
      "tpsa::120",
      "donors::5",
      "acceptors::10",
      "flexibility:0.3:0.7",
      "complexity:0.8:",
      "shape::0.5",
      "rotatableBonds::4",
      "stereoCenters:1:3",
      "smallRings:2:",
      "aromaticRings::2",
      "basicN:1:",
      "acidicO:1:",
      "toxicity::2"
    };
    assertEquals(ranges.length, getPropertyCount());
    for (int i = 0; i < ranges.length; i++) {
      String[] tuple = ranges[i].split(":", -1);
      assertEquals(i, getTypeFromCode(tuple[0]));
      assertEquals(tuple[1], getPreferredMin(i));
      assertEquals(tuple[2], getPreferredMax(i));
      assertEquals(tuple[1], getMinText(i));
      assertEquals(tuple[2], getMaxText(i));
      double lo = tuple[1].isEmpty() ? Double.NaN : Double.parseDouble(tuple[1]);
      double hi = tuple[2].isEmpty() ? Double.NaN : Double.parseDouble(tuple[2]);
      double width = getHalfFitnessWidth(i);
      assertTrue(width > 0);
      double edge = Double.isNaN(hi - lo) ? 0.5 : 0.5 / (1 + Math.exp(-(hi - lo) / width));
      if (Double.isFinite(lo)) assertEquals(edge, getValuation(lo, lo, hi, width), 1e-14);
      if (Double.isFinite(hi)) assertEquals(edge, getValuation(hi, lo, hi, width), 1e-14);
    }
  }

  @Test
  void shapeAndCounts() {
    assertEquals(-1, MolecularShapeCalculator.assessShape(new StereoMolecule()));
    assertEquals(0, MolecularShapeCalculator.assessShape(molecule("C")));
    assertEquals(1, MolecularShapeCalculator.assessShape(molecule("CCCCC")));
    assertEquals(3f / 5, MolecularShapeCalculator.assessShape(molecule("CC(C)(C)C")));
    assertEquals(4f / 6, MolecularShapeCalculator.assessShape(molecule("C1CCCCC1")));
    assertEquals(1, new PropertyCalculator(molecule("CCCC")).getRotatableBondCount());
    assertEquals(0, new PropertyCalculator(molecule("CC(C)(C)C")).getRotatableBondCount());
    assertEquals(1, new PropertyCalculator(molecule("F[C@H](Cl)Br")).getStereoCenterCount());
    assertEquals(0, new PropertyCalculator(molecule("FC(F)Br")).getStereoCenterCount());
    assertEquals("-1.0\t0\t1", new DruglikenessPredictor().getDruglikenessString(molecule("[He]")));
  }

  private static List<String> contributions(ParameterizedStringList detail) {
    List<String> result = new ArrayList<>();
    for (int i = 0; i < detail.getSize(); i++) {
      assertEquals(ParameterizedStringList.cStringTypeText, detail.getStringTypeAt(i));
      String line = detail.getStringAt(i);
      if (line.contains("AtomType:") || line.startsWith("Base value"))
        result.add(line.replaceAll(" +", " "));
    }
    return result;
  }

  @Test
  void ethanol() {
    StereoMolecule m = molecule("CCO");
    PropertyCalculator pc = new PropertyCalculator(m);
    DecimalFormat f = new DecimalFormat("#0.000");
    List<String> logP =
        List.of(
            "1 * " + f.format(0.4886) + " AtomType: 0x90002",
            "1 * " + f.format(-0.0749) + " AtomType: 0x90004",
            "1 * " + f.format(-0.3632) + " AtomType: 0x54090002");
    assertEquals(logP, contributions(new CLogPPredictor().getDetail(m)));
    assertEquals(logP, contributions(pc.getLogPDetail()));
    assertEquals(0.4886 - 0.0749 - 0.3632, pc.getLogP(), 1e-7);
    List<String> logS =
        List.of(
            "Base value = -0.530",
            "1 * " + f.format(-0.227) + " AtomType: 0x90002",
            "1 * " + f.format(0.106) + " AtomType: 0x90004",
            "1 * " + f.format(0.174) + " AtomType: 0x54090002");
    assertEquals(logS, contributions(new SolubilityPredictor().getDetail(m)));
    assertEquals(logS, contributions(pc.getLogSDetail()));
    assertEquals(-0.530 - 0.227 + 0.106 + 0.174, pc.getLogS(), 1e-7);
    List<String> psa = List.of("1 * 20.23 AtomType: [OH]-*");
    assertEquals(psa, contributions(new PolarSurfaceAreaPredictor().getDetail(m)));
    assertEquals(psa, contributions(pc.getPolarSurfaceAreaDetail()));
    assertEquals(20.23, pc.getPolarSurfaceArea(), 2e-6);
    TotalSurfaceAreaPredictor tsa = new TotalSurfaceAreaPredictor();
    assertEquals(
        List.of(
            "1 * 13.76 AtomType: [CH2](-*)-*",
            "1 * 19.01 AtomType: [CH3]-*",
            "1 * 13.1 AtomType: [OH]-*"),
        contributions(tsa.getDetail(m)));
    assertEquals(13.76 + 19.01 + 13.10, tsa.assessTotalSurfaceArea(m), 4e-6);
  }

  @Test
  void cancelledAndEmptySearch() {
    ToxicityPredictor predictor = new ToxicityPredictor();
    StereoMolecule empty = new StereoMolecule();
    for (int i = 0; i < ToxicityPredictor.cRiskTypes; i++) {
      assertEquals(ToxicityPredictor.cUnknownRisk, predictor.assessRisk(empty, i, () -> true));
      assertEquals(ToxicityPredictor.cNoRisk, predictor.assessRisk(empty, i, null));
      ParameterizedStringList detail = predictor.getDetail(empty, i);
      assertEquals(1, detail.getSize());
      assertEquals(ParameterizedStringList.cStringTypeText, detail.getStringTypeAt(0));
      assertEquals(
          "No indication for " + ToxicityPredictor.cRiskNameN[i] + " found.",
          detail.getStringAt(0));
    }
  }
}
