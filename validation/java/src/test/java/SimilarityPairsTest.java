import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.SimilarityMulticore;
import com.actelion.research.calc.regression.knn.KNNRegression;
import com.actelion.research.chem.descriptor.*;
import com.actelion.research.util.datamodel.*;
import java.io.File;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.TimeUnit;
import org.junit.jupiter.api.Test;

class SimilarityPairsTest {
  private static final boolean PIN = true;

  private static List<IdentifiedObject<double[]>> data() {
    return List.of(
        new IdentifiedObject<>(new double[] {1, 0}, 41),
        new IdentifiedObject<>(new double[] {0, 1}, 19),
        new IdentifiedObject<>(new double[] {3, 4}, 75));
  }

  private static void check(
      SimilarityMulticore<double[]> engine,
      List<IdentifiedObject<double[]>> left,
      List<IdentifiedObject<double[]>> right,
      boolean upper) {
    var matrix = engine.getSimilarityMatrix();
    assertEquals(left.size(), matrix.rows());
    assertEquals(right.size(), matrix.cols());
    Map<List<Integer>, Double> expected = new HashMap<>();
    for (int i = 0; i < left.size(); i++)
      for (int j = 0; j < right.size(); j++) {
        int a = (int) left.get(i).getId(), b = (int) right.get(j).getId();
        // Unit vectors and a 3-4-5 direction. A zero result is floored by the worker.
        double score =
            a == b ? 1.0 : a + b == 60 ? 0.01 : a + b == 116 ? (double) 0.6f : (double) 0.8f;
        assertEquals(score, matrix.get(i, j));
        if (!upper || i <= j) expected.put(List.of(a, b), score);
      }
    int count = expected.size();
    assertEquals(count, engine.getCalculatedSimilarityValues());
    while (engine.hasMoreResults()) {
      var result = engine.getNextResult();
      assertEquals(expected.remove(List.of(result.x, result.y)), Double.valueOf(result.getScore()));
    }
    assertTrue(expected.isEmpty());
    assertNull(engine.getNextResult());
    assertEquals(PIN && upper ? count - left.size() : count, engine.getSimilarities2Calculate());
  }

  @Test
  void rectangular() throws Exception {
    var inputs = data();
    var c = new SimilarityCalculatorDoubleArray();
    ISimilarityCalculator<double[]> calculator = c;
    assertEquals("SimCalcDblArray", calculator.getInfo().shortName);
    assertEquals("SimilarityCalculatorDoubleArray", c.getInfo().name);
    assertEquals(
        0.6f,
        calculator
            .getThreadSafeCopy()
            .getSimilarity(inputs.get(0).getData(), inputs.get(2).getData()));
    if (Runtime.getRuntime().availableProcessors() > 1) {
      var engine = new SimilarityMulticore<>(c);
      assertFalse(engine.hasMoreResults());
      engine.run(inputs, inputs);
      check(engine, inputs, inputs, false);
    }
    for (int workers : new int[] {1, 2}) {
      var engine = new SimilarityMulticore<>(c, workers);
      if (workers == 1) engine.setVerbose();
      var second = List.of(inputs.get(2), inputs.get(1));
      engine.run(inputs, second);
      check(engine, inputs, second, false);
      long rate = engine.getCalculationsPerSecond();
      assertTrue(rate == -1 || rate >= 0);
      engine.run(inputs, inputs);
      assertEquals(9, engine.getSimilarities2Calculate());
      // The next run replaces unconsumed results.
      engine.run(inputs.get(1), inputs);
      check(engine, List.of(inputs.get(1)), inputs, false);
    }
  }

  private static void triangular(int size, int workers) throws Exception {
    var inputs = data().subList(0, size);
    var engine = new SimilarityMulticore<>(new SimilarityCalculatorDoubleArray(), workers);
    engine.run(inputs);
    check(engine, inputs, inputs, true);
  }

  public static class OneProcessor {
    public static void main(String[] args) throws Exception {
      if (Runtime.getRuntime().availableProcessors() != 1) throw new AssertionError();
      var engine = new SimilarityMulticore<>(new SimilarityCalculatorDoubleArray());
      try {
        engine.run(data(), data());
        System.out.println(engine.getCalculatedSimilarityValues());
      } catch (IllegalArgumentException e) {
        System.out.println("pool rejected");
      }
      var knn = new KNNRegression();
      knn.setNeighbours(1);
      try {
        knn.createModel(
            new ModelXYIndex(
                new Matrix(new double[][] {{1, 0}, {0, 1}}),
                new Matrix(new double[][] {{7}, {11}})));
        System.out.println(knn.calculateYHat(new double[] {1, 0}));
      } catch (IllegalArgumentException e) {
        System.out.println("model rejected");
      }
    }
  }

  private static void singleCpu() throws Exception {
    Set<String> cp = new LinkedHashSet<>();
    for (Class<?> t :
        List.of(
            SimilarityPairsTest.class,
            SimilarityMulticore.class,
            KNNRegression.class,
            Matrix.class))
      cp.add(Path.of(t.getProtectionDomain().getCodeSource().getLocation().toURI()).toString());
    Process p =
        new ProcessBuilder(
                Path.of(System.getProperty("java.home"), "bin", "java").toString(),
                "-Xmx128m",
                "-XX:ActiveProcessorCount=1",
                "-cp",
                String.join(File.pathSeparator, cp),
                OneProcessor.class.getName())
            .start();
    try {
      assertTrue(p.waitFor(25, TimeUnit.SECONDS));
      assertEquals(0, p.exitValue(), () -> p.errorReader().lines().toList().toString());
      assertEquals(
          PIN ? List.of("pool rejected", "model rejected") : List.of("9", "7.0"),
          p.inputReader().lines().toList());
    } finally {
      p.destroyForcibly();
    }
  }

  @Test
  void workerCountAndDiagonal() {
    assertAll(
        SimilarityPairsTest::singleCpu,
        () -> triangular(1, 1),
        () -> triangular(2, 1),
        () -> triangular(3, 2));
  }
}
