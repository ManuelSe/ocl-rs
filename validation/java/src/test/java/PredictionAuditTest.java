import static com.actelion.research.chem.prediction.MolecularPropertyHelper.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.conf.ConformerSet;
import com.actelion.research.chem.descriptor.DescriptorHandlerLongFFP512;
import com.actelion.research.chem.prediction.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class PredictionAuditTest {
  private static final String ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O";
  private static final String CAFFEINE = "Cn1c(=O)c2c(ncn2C)n(C)c1=O";
  private static final String PARACETAMOL = "CC(=O)Nc1ccc(O)cc1";

  private static StereoMolecule standard(String smiles) throws Exception {
    var m = Runner.parse(smiles);
    MoleculeStandardizer.standardize(m, MoleculeStandardizer.MODE_STANDARDIZE_ONLY);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  record Example(String smiles, int mass, int heavy, int donors, int noCount, int rings,
                 double tpsa) {}

  // Neutral structures. Ring and TPSA conventions are compared explicitly for caffeine.
  private static List<Example> panel() {
    return List.of(
        new Example(ASPIRIN, 180, 13, 1, 4, 1, 63.60),
        new Example(PARACETAMOL, 151, 11, 2, 3, 1, 49.33),
        new Example("COc1ccc2cc([C@H](C)C(=O)O)ccc2c1", 230, 17, 1, 3, 2, 46.53),
        new Example("CCN(CC)CC(=O)Nc1c(C)cccc1C", 234, 17, 1, 3, 1, 32.34),
        new Example(CAFFEINE, 194, 14, 0, 6, 2, 61.82),
        new Example("CC(C)Cc1ccc(cc1)C(C)C(=O)O", 206, 15, 1, 2, 1, 37.30),
        new Example("Cc1cc(NS(=O)(=O)c2ccc(N)cc2)no1", 253, 17, 2, 6, 2, 106.60));
  }

  @Test
  void neutralPropertyPanel() throws Exception {
    var surface = new TotalSurfaceAreaPredictor();
    for (var e : panel()) {
      var m = standard(e.smiles);
      var calc = new PropertyCalculator(m);
      assertEquals(e.heavy, calculateProperty(m, MOLECULAR_PROPERTY_NON_H_ATOMS));
      assertEquals(e.mass, calculateProperty(m, MOLECULAR_PROPERTY_MOLWEIGHT));
      assertEquals(e.donors, calc.getDonorCount());
      assertEquals(e.donors, calculateProperty(m, MOLECULAR_PROPERTY_HDONORS));
      assertEquals(e.noCount, calc.getAcceptorCount());
      assertEquals(e.noCount, calculateProperty(m, MOLECULAR_PROPERTY_HACCEPTORS));
      assertEquals(e.rings, calculateProperty(m, MOLECULAR_PROPERTY_SMALLRINGCOUNT));
      double expected = e.tpsa;
      if (e.smiles.equals(CAFFEINE)) {
        // The six-membered ring is nonaromatic in the OCL model.
        assertEquals(1, calculateProperty(m, MOLECULAR_PROPERTY_AROMRINGCOUNT));
        int[] types = surface.getPolarAtomTypeCounts(m);
        assertEquals(2, types[0]);
        assertEquals(1, types[20]);
        expected -= 2 * (4.93 - 3.24);
      } else {
        assertEquals(e.rings, calculateProperty(m, MOLECULAR_PROPERTY_AROMRINGCOUNT), e.smiles);
      }
      assertEquals(expected, calc.getPolarSurfaceArea(), 0.00005, e.smiles);
      assertEquals(expected, calculateProperty(m, MOLECULAR_PROPERTY_TPSA), 0.00005);
      float polar = surface.assessPolarSurfaceArea(m);
      float nonpolar = surface.assessNonPolarSurfaceArea(m);
      assertTrue(polar > 0 && nonpolar > 0);
      assertEquals(polar + nonpolar, surface.assessTotalSurfaceArea(m));
      assertEquals(polar / (polar + nonpolar), surface.assessRelativePolarSurfaceArea(m));
      int[] a = surface.getPolarAtomTypeCounts(m);
      int[] b = surface.getNonPolarAtomTypeCounts(m);
      assertEquals(e.heavy, Arrays.stream(a, 0, PolarSurfaceAreaPredictor.getPolarAtomTypeCount()).sum()
          + Arrays.stream(b, 0, TotalSurfaceAreaPredictor.getNonPolarAtomTypeCount()).sum());
    }
  }

  @Test
  void fragmentsAndNitroConvention() throws Exception {
    var h = new PolarSurfaceAreaPredictor();
    var examples = Map.of("C1CO1", 12.53, "C1CN1", 21.94, "CS(=O)C", 36.28,
        "CC#N", 23.79, "CP(C)C", 13.59, "c1ccncc1", 12.89, "c1ccoc1", 13.14,
        "CS", 38.80, "c1ccccc1", 0.0);
    for (var e : examples.entrySet())
      assertEquals(e.getValue(), h.assessPSA(standard(e.getKey())), 0.00001, e.getKey());
    var nitro = standard("O=[N+]([O-])c1ccccc1");
    assertEquals(11.68 + 2 * 17.07, h.assessPSA(nitro), 0.00001);
    assertEquals(2, h.getPolarAtomTypeCounts(nitro)[28]);
    assertEquals(1, h.getPolarAtomTypeCounts(nitro)[3]);
  }

  @Test
  void modelTransformsAndContributions() throws Exception {
    var logP = new CLogPPredictor();
    for (var e : panel()) {
      var m = standard(e.smiles);
      var a = new PropertyCalculator(m);
      var b = new PropertyCalculator(new IDCodeParser().getCompactMolecule(m.getIDCode()));
      assertTrue(Double.isFinite(a.getLogS()) && a.getLogS() != SolubilityPredictor.cSolubilityUnknown);
      assertTrue(Double.isFinite(a.getLogP()) && a.getLogP() != CLogPPredictor.cCLogPUnknown);
      assertEquals(a.getLogS(), b.getLogS(), 0.00001);
      assertEquals(a.getLogP(), b.getLogP(), 0.00001);
      assertEquals(a.getPolarSurfaceArea(), b.getPolarSurfaceArea());
      float[] values = new float[m.getAtoms()];
      Arrays.fill(values, Float.NaN);
      logP.getCLogPIncrements(m, values);
      float sum = 0;
      int assigned = 0;
      for (float v : values) {
        if (Float.isNaN(v)) continue;
        assertTrue(Float.isFinite(v));
        assigned++;
        sum += v;
      }
      assertTrue(assigned > 0);
      assertEquals(sum, a.getLogP());
      assertEquals(a.getLogP(), calculateProperty(m, MOLECULAR_PROPERTY_CLOGP));
      assertEquals(a.getLogS(), calculateProperty(m, MOLECULAR_PROPERTY_CLOGS));
    }
    var unsupported = new PropertyCalculator(standard("[Xe]"));
    var detail = unsupported.getLogPDetail();
    assertTrue(detail.getStringAt(detail.getSize() - 1).contains("Warning"));
    assertEquals(0, unsupported.getLogP());
    assertEquals(-0.530f, unsupported.getLogS());
  }

  @Test
  void catalogueAndHydrogenConvention() throws Exception {
    Set<String> codes = new HashSet<>();
    for (int i = 0; i < getPropertyCount(); i++) {
      assertTrue(codes.add(getPropertyCode(i)));
      assertEquals(i, getTypeFromCode(getPropertyCode(i)));
      assertEquals(i, getTypeFromName(getPropertyName(i)));
      assertTrue(getRangeMin(i) < getRangeMax(i));
      assertTrue(getHalfFitnessWidth(i) > 0);
    }
    assertEquals(-1, getTypeFromCode("absent"));
    assertTrue(Float.isNaN(calculateProperty(standard("CC"), -1)));
    for (int isotope = 1; isotope <= 3; isotope++) {
      var m = standard(isotope == 1 ? "CCO" : "[" + isotope + "H]OCC");
      assertEquals(45 + isotope, m.getMolweight());
      int heavy = 0;
      for (int i = 0; i < m.getAllAtoms(); i++) if (m.getAtomicNo(i) > 1) heavy++;
      assertEquals(3, heavy);
      assertEquals(isotope == 1 ? 3 : 4, calculateProperty(m, MOLECULAR_PROPERTY_NON_H_ATOMS));
      assertEquals(1, calculateProperty(m, MOLECULAR_PROPERTY_HDONORS));
    }
  }

  @Test
  void scoreAndValuationBoundaries() {
    double absent = Double.NaN;
    assertTrue(Double.isNaN(getValuation(absent, 1, 2, 1)));
    assertEquals(1, getValuation(3, absent, absent, 1));
    assertEquals(0.5, getValuation(1, 1, absent, 1));
    assertEquals(0.5, getValuation(2, absent, 2, 1));
    assertEquals(getValuation(-2, 0, absent, 2), getValuation(2, absent, 0, 2));
    double center = 81.0 / 256;
    assertEquals(center, DrugScoreCalculator.calculate(5, -5, 500, 0, null));
    assertEquals(center * 0.8 * 0.6, DrugScoreCalculator.calculate(5, -5, 500, 0,
        new int[] {ToxicityPredictor.cLowRisk, ToxicityPredictor.cHighRisk}));
    assertTrue(DrugScoreCalculator.calculate(4, -4, 400, 1, null) > center);
    assertTrue(DrugScoreCalculator.calculate(6, -6, 600, -1, null) < center);
  }

  @Test
  void freshDrugDetails() throws Exception {
    var p = new DruglikenessPredictor();
    assertEquals(-1, p.assessDruglikeness(standard("C"), null));
    assertNull(p.getDetail());
    assertEquals(DruglikenessPredictor.cDruglikenessUnknown,
        p.assessDruglikeness(standard(ASPIRIN), () -> true));
    assertNull(p.getDetail());
    var indexed = new DruglikenessPredictorWithIndex();
    for (String s : List.of(ASPIRIN, PARACETAMOL)) {
      var m = standard(s);
      double score = p.assessDruglikeness(m, null);
      assertNotEquals(DruglikenessPredictor.cDruglikenessUnknown, score);
      var detail = p.getDetail();
      assertTrue(detail.getSize() > 2);
      int n = 0;
      double positive = 0, penalty = 0;
      for (int i = 2; i < detail.getSize(); i += 2) {
        assertEquals(ParameterizedStringList.cStringTypeIDCode, detail.getStringTypeAt(i));
        assertEquals(ParameterizedStringList.cStringTypeDouble, detail.getStringTypeAt(i + 1));
        double v = Double.parseDouble(detail.getStringAt(i + 1));
        if (v < -1) penalty += v;
        else { positive += v; n++; }
      }
      assertTrue(n > 0);
      assertEquals(penalty + positive / Math.sqrt(n) + 0.0625 * (n - 40), score);
      long[] index = new DescriptorHandlerLongFFP512().createDescriptor(m);
      // Indexed and unindexed predictors ship different fragment tables.
      double internal = indexed.assessDruglikeness(m, null, null);
      assertNotEquals(DruglikenessPredictorWithIndex.cDruglikenessUnknown, internal);
      assertTrue(Double.isFinite(internal));
      assertEquals(internal, indexed.assessDruglikeness(m, index, null));
      assertEquals(DruglikenessPredictorWithIndex.cDruglikenessUnknown,
          indexed.assessDruglikeness(m, index, () -> true));
    }
  }

  @Test
  void staleDrugDetails() throws Exception {
    // prediction-001. A single predictor is used sequentially on one thread.
    var p = new DruglikenessPredictor();
    p.assessDruglikeness(standard(ASPIRIN), null);
    var previous = p.getDetail();
    assertNotNull(previous);
    assertEquals(-1, p.assessDruglikeness(standard("C"), null));
    assertSame(previous, p.getDetail());
    p.assessDruglikeness(standard(ASPIRIN), null);
    previous = p.getDetail();
    assertNotNull(previous);
    assertEquals(DruglikenessPredictor.cDruglikenessUnknown,
        p.assessDruglikeness(standard(PARACETAMOL), () -> true));
    assertSame(previous, p.getDetail());
  }

  private static Conformer box(double z) throws Exception {
    var c = new Conformer(standard("C1CCC1"));
    c.setCoordinates(0, new Coordinates(-1, -1, z));
    c.setCoordinates(1, new Coordinates(-1, 1, -z));
    c.setCoordinates(2, new Coordinates(1, 1, z));
    c.setCoordinates(3, new Coordinates(1, -1, -z));
    return c;
  }

  @Test
  void finiteExtent() throws Exception {
    assertTrue(Double.isNaN(GlobularityCalculator.assessGlobularity(new ConformerSet())));
    for (double z : new double[] {0, 0.25, 0.5, 1}) {
      assertEquals(z, GlobularityCalculator.assessGlobularityFromSVD(box(z)));
      var moved = box(z).translate(3, 4, 5);
      assertEquals(z, GlobularityCalculator.assessGlobularityFromSVD(moved));
      // The current implementation centers and aligns in place.
      assertNotEquals(5 + z, moved.getZ(0));
    }
  }

  @Test
  void zeroExtent() throws Exception {
    // prediction-002. A point has zero extent and a line has zero thickness.
    var point = new Conformer(standard("[Xe]"));
    point.setCoordinates(0, new Coordinates(3, 4, 5));
    var line = new Conformer(standard("CC"));
    line.setCoordinates(0, new Coordinates(0, 0, 0));
    line.setCoordinates(1, new Coordinates(1, 0, 0));
    assertEquals(1, GlobularityCalculator.assessGlobularityFromSVD(point));
    assertEquals(Double.MIN_VALUE, GlobularityCalculator.assessGlobularityFromSVD(line));
  }
}
