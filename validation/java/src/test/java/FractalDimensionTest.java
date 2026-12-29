import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.mcs.ExhaustiveFragmentGeneratorBonds;
import com.actelion.research.chem.prediction.FastMolecularComplexityCalculator;
import com.actelion.research.chem.properties.complexity.*;
import com.actelion.research.chem.properties.fractaldimension.*;
import java.awt.Point;
import java.io.File;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;

class FractalDimensionTest {
  private static final boolean PIN = true;
  private final boolean oldStats = ExhaustiveFragmentsStatistics.isELUSIVE();
  private final boolean oldGenerator = ExhaustiveFragmentGeneratorBonds.isELUSIVE();

  @AfterEach
  void resetLogging() {
    ExhaustiveFragmentsStatistics.setELUSIVE(oldStats);
    ExhaustiveFragmentGeneratorBonds.setELUSIVE(oldGenerator);
  }

  private static StereoMolecule mol(String s) {
    var m = new SmilesParser().parseMolecule(s);
    m.ensureHelperArrays(Molecule.cHelperRings);
    return m;
  }

  private static InputObjectFracDimCalc input(String s) {
    return new InputObjectFracDimCalc(mol(s), 57, s);
  }

  // Avoid a 200-million-slot initial HashSet capacity on the first insertion.
  // Only an empty set is replaced. The fragment generator and IDCode path are unchanged.
  private static void smallSet(ExhaustiveFragmentsStatistics stats)
      throws ReflectiveOperationException {
    var f = ExhaustiveFragmentsStatistics.class.getDeclaredField("hsIdCode");
    assertTrue(f.trySetAccessible());
    assertTrue(((HashSet<?>) f.get(stats)).isEmpty());
    f.set(stats, new HashSet<>());
  }

  private static FractalDimensionMolecule calculator() throws ReflectiveOperationException {
    var calculator = new FractalDimensionMolecule(5000, false);
    var f = FractalDimensionMolecule.class.getDeclaredField("exhaustiveFragmentsStatistics");
    assertTrue(f.trySetAccessible());
    smallSet((ExhaustiveFragmentsStatistics) f.get(calculator));
    return calculator;
  }

  private static List<Point> counts(String labels) {
    var counts = new ArrayList<Point>();
    for (int edges = 1; edges < labels.length() - 1; edges++) {
      Set<String> unique = new HashSet<>();
      for (int start = 0; start + edges < labels.length(); start++) {
        String forward = labels.substring(start, start + edges + 1);
        String reverse = new StringBuilder(forward).reverse().toString();
        unique.add(forward.compareTo(reverse) < 0 ? forward : reverse);
      }
      counts.add(new Point(edges, unique.size()));
    }
    return counts;
  }

  @Test
  void pathCounts() {
    for (int n = 4; n <= 8; n++)
      for (int mask = 0; mask < (1 << n); mask++) {
        StringBuilder path = new StringBuilder();
        for (int i = 0; i < n; i++) path.append((mask & (1 << i)) == 0 ? 'C' : 'N');
        var list = counts(path.toString());
        var ys = list.stream().map(p -> p.y).toList();
        int first = ys.indexOf(Collections.max(ys));
        assertEquals(first, FractalDimensionMolecule.getIndexMaxNumUniqueFrags(list));
        assertEquals(list.get(first), FractalDimensionMolecule.getMaxNumUniqueFrags(list));
        assertEquals(
            ys.stream().limit(first + 1).mapToInt(Integer::intValue).sum(),
            FractalDimensionMolecule.getSumUniqueFrags(list));
      }
  }

  @Test
  void laterPeak() throws Exception {
    var calculator = calculator();
    for (var s : List.of("CCCCNNC", "CNNCCCC", "CC(C)C(C)O")) {
      var in = input(s);
      String id = in.getData().getIDCode();
      var result = calculator.process(in);
      boolean branched = s.contains("(");
      for (var r : List.of(result, new ResultFracDimCalc(result))) {
        assertEquals(s, r.getSmiles());
        assertEquals(57, r.getId());
        assertEquals(branched ? 6 : 7, r.getAtomCount());
        assertEquals(branched ? 5 : 6, r.getBondCount());
        assertEquals(3, r.getBondsAtMaxFrag());
        assertEquals(4, r.getMaxNumUniqueFrags());
        assertEquals(branched ? 8 : 10, r.getSumUniqueFrags());
        assertEquals(Math.log(4) / Math.log(3), r.getFractalDimension(), 1e-15);
        assertEquals("", r.getMessage());
        assertEquals(
            s + "\t57\t" + (branched ? "8\t6\t5" : "10\t7\t6") + "\t3\t4\t1.262\t", r.toString());
      }
      assertEquals(id, in.getData().getIDCode());
    }
  }

  @Test
  void firstPeak() throws Exception {
    var calculator = calculator();
    for (var s : List.of("CCNO", "ONCC", "CCCC", "CCCO", "C1CCCCC1")) {
      var result = calculator.process(input(s));
      int peak = s.equals("CCNO") || s.equals("ONCC") ? 3 : s.equals("CCCO") ? 2 : 1;
      for (var r : List.of(result, new ResultFracDimCalc(result))) {
        assertEquals(0, r.getFractalDimension());
        assertEquals("Zero by definition. Max bond count at one bond.", r.getMessage());
        assertEquals(PIN ? -1 : 1, r.getBondsAtMaxFrag());
        assertEquals(PIN ? -1 : peak, r.getMaxNumUniqueFrags());
        assertEquals(PIN ? -1 : peak, r.getSumUniqueFrags());
        var fields = r.toString().split("\t", -1);
        assertEquals("0.000", fields[7]);
        assertEquals(Integer.toString(PIN ? -1 : peak), fields[2]);
        assertEquals(Integer.toString(PIN ? -1 : 1), fields[5]);
        assertEquals(fields[2], fields[6]);
      }
    }
  }

  @Test
  void outsideLimits() throws Exception {
    var calculator = new FractalDimensionMolecule(5000, false);
    for (var s : List.of("CCO", "C".repeat(130))) {
      var r = calculator.process(input(s));
      assertTrue(Double.isNaN(r.getFractalDimension()));
      assertEquals(-1, r.getBondsAtMaxFrag());
      assertEquals(-1, r.getMaxNumUniqueFrags());
      assertEquals(-1, r.getSumUniqueFrags());
      assertEquals(
          "Num bonds in molecule "
              + (s.equals("CCO") ? "below limit of 3." : "above limit of 128."),
          r.getMessage());
    }
    var in = input("[2H]CCO");
    var r = new ResultFracDimCalc(new InputObjectFracDimCalc(in));
    assertEquals(3, r.getAtomCount());
    assertEquals(2, r.getBondCount());
    assertEquals("[2H]CCO", r.getSmiles());
    assertEquals(57, r.getId());
    assertTrue(Double.isNaN(r.getFractalDimension()));
    assertEquals("", r.getMessage());
  }

  @Test
  void columnNames() {
    for (var suffix : List.of("Structure", "Parent")) {
      var h =
          suffix.equals("Structure")
              ? new ResultFracDimCalcHeaderTags()
              : new ResultFracDimCalcHeaderTags(suffix);
      String end = "_" + suffix;
      assertEquals("SMILES" + end, h.getTagSmiles());
      assertEquals("MoleculeId" + end, h.getTagId());
      assertEquals("AtomCountNonH" + end, h.getTagAtomCount());
      assertEquals((PIN ? "AtomCountNonH" : "BondCountNonH") + end, h.getTagBondCount());
      assertEquals("SumUniqueFragmentsCalculated" + end, h.getTagSumUniqueFragmentsCalc());
      assertEquals("BondNumberAtMaxNumFragCalculated" + end, h.getTagBondsAtMaxFragsCalc());
      assertEquals("MaxNumUniqueFragmentsCalculated" + end, h.getTagMaxNumUniqueFragmentsCalc());
      assertEquals("FractalDimension" + end, h.getTagFractalDimension());
      assertEquals("Message" + end, h.getTagMessage());
      assertEquals("SuccessCalcFracDim" + end, h.getTagOutcome());
      var columns =
          List.of(
              h.getTagSmiles(),
              h.getTagId(),
              h.getTagSumUniqueFragmentsCalc(),
              h.getTagAtomCount(),
              h.getTagBondCount(),
              h.getTagBondsAtMaxFragsCalc(),
              h.getTagMaxNumUniqueFragmentsCalc(),
              h.getTagFractalDimension(),
              h.getTagMessage());
      assertEquals(String.join("\t", columns), h.toStringHeader());
      assertEquals(PIN ? 8 : 9, new HashSet<>(columns).size());
      var fields = new ArrayList<>(columns.subList(2, 9));
      fields.add("SuccessCalcFracDim" + end);
      assertEquals(fields, h.getHeaderTags());
      fields.addAll(columns.subList(0, 2));
      assertEquals(fields, h.getHeaderTags4SMILES());
    }
  }

  @TempDir Path dir;

  public static class Cli {
    public static void main(String[] args) throws Throwable {
      FractalDimensionMoleculeMain.main(new String[] {"-i", "paths.smi", "-w", ".", "-c", "5"});
    }
  }

  @Test
  void commandLineRow() throws Throwable {
    // Independently check the size fields and the short-graph branch of the CLI row.
    var ethanol = mol("CCO");
    assertEquals(3, ethanol.getAtoms());
    assertEquals(2, ethanol.getBonds());
    Path file = dir.resolve("paths.smi");
    Files.writeString(file, "CCO\n");
    var paths = new LinkedHashSet<String>();
    for (Class<?> c :
        List.of(
            Cli.class,
            ResultFracDimCalcHeaderTags.class,
            FractalDimensionMolecule.class,
            ExhaustiveFragmentsStatistics.class,
            FractalDimensionMoleculeMain.class))
      paths.add(Path.of(c.getProtectionDomain().getCodeSource().getLocation().toURI()).toString());
    var child =
        new ProcessBuilder(
                Path.of(System.getProperty("java.home"), "bin", "java").toString(),
                "-Xmx128m",
                "-cp",
                String.join(File.pathSeparator, paths),
                Cli.class.getName())
            .directory(dir.toFile())
            .redirectErrorStream(true)
            .redirectOutput(dir.resolve("log").toFile())
            .start();
    try {
      assertTrue(child.waitFor(20, TimeUnit.SECONDS));
      assertEquals(0, child.exitValue());
    } finally {
      child.destroyForcibly();
      assertTrue(child.waitFor(5, TimeUnit.SECONDS));
    }
    var lines = Files.readAllLines(dir.resolve("fractalDimensionMoleculeResult.txt"));
    assertEquals(2, lines.size());
    assertEquals(9, lines.getFirst().split("\t", -1).length);
    assertEquals(
        "CCO\t0\t-1\t3\t2\t-1\t-1\tNaN\tNum bonds in molecule below limit of 3.", lines.getLast());
  }

  @Test
  void fastScore() throws Exception {
    for (var path :
        List.of("CCNO", "CCCCCC", "CCCNCC", "CCCCNNC", "CNNCCCC", "CCCCCCCCCCCNCCCCCC")) {
      var m = mol(path);
      MoleculeStandardizer.standardize(m, 0);
      String before = m.getIDCode();
      int k = Math.min((path.length() - 1) / 2, 7);
      float expected = k < 2 ? 0 : (float) Math.log(counts(path).get(k - 1).y) / k;
      assertEquals(expected, FastMolecularComplexityCalculator.assessComplexity(m));
      assertEquals(before, m.getIDCode());
    }
  }

  @Test
  void fragmentMasks() {
    var hash = new FragmentDefinedByBondsHasher();
    var factory = new BitArray128Factory();
    var zero = new BitArray128();
    assertEquals(0, hash.calculateHash(zero));
    var bits = new BitArray128();
    for (int pos : new int[] {0, 63, 64, 127}) {
      bits.setBit(pos);
      int value = hash.calculateHash(bits);
      var same = new BitArray128(bits);
      factory.calculateHash(same);
      assertEquals(same.hashCode(), value);
      assertEquals(0, hash.calculateHash(zero));
      assertEquals(value, hash.calculateHash(same));
      assertTrue(bits.isBitSet(pos));
    }
  }

  private static ExhaustiveFragmentsStatistics collector() throws ReflectiveOperationException {
    var stats = new ExhaustiveFragmentsStatistics(128, 1, 5000);
    smallSet(stats);
    stats.setCollectFragmentIdCodes(true);
    return stats;
  }

  @Test
  void smallerRequest() throws Exception {
    var stats = collector();
    stats.create(mol("CCCCN"), 3);
    var three = stats.getLiLiIdCode().get(3);
    assertEquals(2, three.size());
    for (var bytes : three)
      assertEquals(3, new IDCodeParser().getCompactMolecule(bytes.toStringString()).getBonds());
    stats.create(mol("CCO"), 2);
    assertEquals(1, stats.getLiLiIdCode().get(2).size());
    assertEquals(PIN ? 2 : 0, stats.getLiLiIdCode().get(3).size());
  }

  @Test
  void freshRequest() throws Exception {
    var stats = collector();
    for (var path : List.of("CCO", "CCN")) {
      var result = stats.create(mol(path), 2);
      assertEquals(2, result.getExhaustiveStatistics().size());
      var pair = result.getExhaustiveStatistics().getLast();
      assertEquals(1, pair.getFragments());
      assertEquals(1, pair.getUnique());
      var ids = stats.getLiLiIdCode();
      assertEquals(1, ids.get(2).size());
      var decoded = new IDCodeParser().getCompactMolecule(ids.get(2).getLast().toStringString());
      decoded.setFragment(false);
      assertEquals(mol(path).getIDCode(), decoded.getIDCode());
      assertTrue(ids.stream().skip(3).allMatch(List::isEmpty));
    }
  }
}
