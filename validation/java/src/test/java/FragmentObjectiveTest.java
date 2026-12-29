import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.mcs.ExhaustiveFragmentGeneratorBonds;
import com.actelion.research.chem.mcs.ExhaustiveFragmentGeneratorParallizer;
import com.actelion.research.chem.mcs.RunBondVector2IdCode;
import com.actelion.research.chem.properties.complexity.*;
import com.actelion.research.util.Pipeline;
import java.util.*;
import java.util.concurrent.*;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;

class FragmentObjectiveTest {
  private static StereoMolecule mol(String s) {
    var m = new SmilesParser().parseMolecule(s);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static BitArray128 bits(int mask) {
    var b = new BitArray128();
    for (int i = 0; i < 4; i++) if ((mask & (1 << i)) != 0) b.setBit(i);
    return b;
  }

  private static MultipleNonOverlapSolution solution(int mask) {
    return new MultipleNonOverlapSolution(1, new FragmentDefinedByBondsIdCode(bits(mask)), 0);
  }

  @Test
  void boundsAndCoverageOrder() throws Exception {
    var parallel = new ExhaustiveFragmentGeneratorParallizer(128);
    assertTrue(parallel.getFragmentList().isEmpty());
    var defaults = new ExhaustiveFragmentsStatistics(128, 5000);
    assertEquals(128, defaults.getMaximumNumberBondsInMolecule());
    assertNull(defaults.getLiLiIdCode());
    var stats = new ExhaustiveFragmentsStatistics(128, 2, 5000);
    assertFalse(stats.isCapacityLimitBreakes());
    assertFalse(ExhaustiveFragmentsStatistics.isELUSIVE());
    boolean generatorLog = ExhaustiveFragmentGeneratorBonds.isELUSIVE();
    try {
      ExhaustiveFragmentsStatistics.setELUSIVE(true);
      assertTrue(ExhaustiveFragmentsStatistics.isELUSIVE());
      assertTrue(ExhaustiveFragmentGeneratorBonds.isELUSIVE());
    } finally {
      ExhaustiveFragmentsStatistics.setELUSIVE(false);
      ExhaustiveFragmentGeneratorBonds.setELUSIVE(generatorLog);
    }
    var one = solution(8);
    var two = solution(3);
    var cmp = ExhaustiveFragmentsStatistics.getComparatorCoverage();
    assertTrue(cmp.compare(one, two) < 0);
    assertTrue(cmp.compare(two, one) > 0);
    assertEquals(0, cmp.compare(two, solution(12)));
    // No insertion into the 200-million-entry set. Real nonempty runs live in FragmentWorkers.
    var input = mol("C");
    var result = stats.create(input, 1);
    assertNotSame(input, result.getMol());
    assertEquals(1, result.getAtoms());
    assertEquals(0, result.getBonds());
    var row = result.getExhaustiveStatistics().get(0);
    assertEquals(0, row.getFragments());
    assertEquals(0, row.getUnique());
    assertEquals(Double.POSITIVE_INFINITY, row.getRatioCoveredBonds());
    stats.setCollectFragmentIdCodes(false);
    assertNull(stats.getLiLiIdCode());
  }

  @Test
  void workersDrainAndRestart() throws Exception {
    var m = mol("CCOCC");
    String original = m.getIDCode();
    var left = new RunBondVector2IdCode(m);
    var right = new RunBondVector2IdCode(m);
    var pool = Executors.newFixedThreadPool(2);
    try {
      for (int size : new int[] {1, 2, 0, 1}) {
        List<IBitArray> jobs = new ArrayList<>();
        Map<Integer, String> paths = new HashMap<>();
        // Each contiguous window has a string label up to reversal, independent of IDCode.
        if (size != 0)
          for (int i = 0; i < 5 - size; i++) {
            int mask = ((1 << size) - 1) << i;
            jobs.add(bits(mask));
            String forward = "CCOCC".substring(i, i + size + 1);
            String reverse = new StringBuilder(forward).reverse().toString();
            paths.put(mask, forward.compareTo(reverse) < 0 ? forward : reverse);
          }
        var input = new Pipeline<>(jobs);
        var output = new Pipeline<FragmentDefinedByBondsIdCode>();
        left.init(input, output);
        right.init(input, output);
        assertFalse(left.isEndOfRunReached());
        assertFalse(right.isEndOfRunReached());
        var a = pool.submit(() -> left.run());
        var b = pool.submit(() -> right.run());
        a.get(10, TimeUnit.SECONDS);
        b.get(10, TimeUnit.SECONDS);
        assertTrue(left.isEndOfRunReached() && right.isEndOfRunReached());
        assertTrue(input.wereAllDataFetched());
        output.setAllDataIn();
        Map<String, String> labels = new HashMap<>();
        for (var entry : output.pollAll()) {
          assertEquals(size, entry.getBitsSet());
          int mask = 0;
          for (int i = 0; i < 4; i++) if (entry.getBitArray().isBitSet(i)) mask |= 1 << i;
          String expected = paths.remove(mask);
          assertNotNull(expected);
          String id = entry.getIdCode();
          assertFalse(id.isEmpty());
          assertEquals(size, new IDCodeParser().getCompactMolecule(id).getBonds());
          labels.putIfAbsent(expected, id);
          assertEquals(labels.get(expected), id);
        }
        assertTrue(paths.isEmpty());
        assertEquals(size == 0 ? 0 : 2, new HashSet<>(labels.values()).size());
      }
    } finally {
      pool.shutdownNow();
      assertTrue(pool.awaitTermination(10, TimeUnit.SECONDS));
    }
    assertEquals(original, m.getIDCode());
  }

  @Test
  void objectiveAndXml() throws Exception {
    var doc = DocumentBuilderFactory.newInstance().newDocumentBuilder().newDocument();
    var objective = new ObjectiveExhaustiveStatistics();
    var empty = new ResultObjective();
    assertEquals(-1, empty.getFactorIsomorphSymmetric());
    assertEquals(0, empty.getNumRegressionPoints());
    for (String atoms : List.of("CCCCOCCCC", "FCCCNCCOC")) {
      var m = mol(atoms);
      assertEquals(3, ObjectiveExhaustiveStatistics.getNeededNumberOfBondsInFragment(m));
      List<ModelExhaustiveStatistics> rows = new ArrayList<>();
      for (int k = 4; k >= 1; k--) {
        Set<String> paths = new HashSet<>();
        for (int i = 0; i < atoms.length() - k; i++) {
          String window = atoms.substring(i, i + k + 1);
          if (!paths.contains(new StringBuilder(window).reverse().toString())) paths.add(window);
        }
        var row = new ModelExhaustiveStatistics(k, 9 - k, paths.size(), k / 8.0);
        var xml = row.getXMLElement(doc);
        assertEquals(String.valueOf(paths.size()), xml.getAttribute("numUniqueFrags"));
        var copy = ModelExhaustiveStatistics.readXMLElement(xml);
        assertEquals(k, copy.getNumBondsInFragment());
        assertEquals(9 - k, copy.getFragments());
        assertEquals(paths.size(), copy.getUnique());
        assertEquals(k / 8.0, copy.getRatioCoveredBonds());
        rows.add(copy);
      }
      rows.sort(ModelExhaustiveStatistics.getComparatorNumBonds());
      // On equally spaced x=1,2,3, the fitted slope is half the endpoint difference.
      boolean symmetric = atoms.startsWith("C");
      double slope = 0.5 * Math.log(symmetric ? 3.0 / 2 : 5.0 / 4);
      for (int n : new int[] {3, 4}) {
        var result = objective.calculateScore(new ResultFragmentsStatistic(m, rows.subList(0, n)));
        assertEquals(3, result.getNumRegressionPoints());
        assertEquals(slope, result.getSlope(), 1e-14);
        // Reflected pairs plus the central oxygen give five distinct sites in dibutyl ether.
        assertEquals(slope * (symmetric ? 5.0 / 9 : 1), result.getScore(), 1e-14);
        assertEquals(-1, result.getFactorIsomorphSymmetric());
        assertEquals(0, result.getSlopeFragments());
        result.setSlopeFragments(-1);
        assertEquals(-1, result.getSlopeFragments());
        assertTrue(result.toString().contains("slopeFrags=-1.0"));
      }
    }
  }
}
