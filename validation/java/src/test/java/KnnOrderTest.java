import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.SimilarityMulticore;
import com.actelion.research.calc.regression.knn.*;
import com.actelion.research.util.datamodel.ModelXYIndex;
import java.io.File;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.*;
import org.junit.jupiter.api.Test;

class KnnOrderTest {
  private static final boolean PIN = true;
  private static final double[] QUERY = {1, 0};
  // Cosine similarities are stored as floats. The prediction is weighted in double precision.
  private static final double TWO = (10.0 + 0.8f) / (1.0 + 0.8f);
  private static final double WRONG_PAIR = 10.0 / (1.0 + 0.6f);

  private static void exact(double expected, double actual) {
    if (Double.compare(expected, actual) != 0)
      throw new AssertionError("expected " + expected + " observed " + actual);
  }

  private static KNNRegression train(int k, double[][] x, double[][] y) {
    var model = new KNNRegression();
    exact(3, model.getNeighbours());
    model.setNeighbours(k);
    exact(k, model.getNeighbours());
    model.createModel(new ModelXYIndex(new Matrix(x), new Matrix(y)));
    return model;
  }

  private static void ranking() {
    double[][] x = {{3, 4}, {4, 3}, {1, 0}}, y = {{0}, {1}, {10}};
    int[][] permutations = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
    double[] observed = {10, TWO, WRONG_PAIR, WRONG_PAIR, TWO, TWO};
    for (int i = 0; i < permutations.length; i++) {
      int[] p = permutations[i];
      var m =
          train(
              2,
              new double[][] {x[p[0]], x[p[1]], x[p[2]]},
              new double[][] {y[p[0]], y[p[1]], y[p[2]]});
      exact(TWO, m.calculateYHat(new Matrix(new double[][] {QUERY})).get(0, 0));
      exact(PIN ? observed[i] : TWO, m.calculateYHat(QUERY));
    }
    var low = train(2, new double[][] {{0, 1}, {-1, 0}}, new double[][] {{2}, {8}});
    exact(5, low.calculateYHat(new Matrix(new double[][] {QUERY})).get(0, 0));
    exact(PIN ? 2 : 5, low.calculateYHat(QUERY));
  }

  private static void controls() throws Exception {
    var one = train(1, new double[][] {{1, 0}, {0, 1}}, new double[][] {{7, 20}, {11, 30}});
    var predicted = one.calculateYHat(new Matrix(new double[][] {{0, 1}, {1, 0}}));
    exact(11, predicted.get(0, 0));
    exact(30, predicted.get(0, 1));
    exact(7, predicted.get(1, 0));
    exact(20, predicted.get(1, 1));
    var sorted = train(2, new double[][] {{1, 0}, {4, 3}, {3, 4}}, new double[][] {{10}, {1}, {0}});
    var pool = Executors.newFixedThreadPool(2);
    try {
      List<Callable<Double>> calls = new ArrayList<>();
      for (int i = 0; i < 24; i++) {
        calls.add(() -> sorted.calculateYHat(QUERY));
        calls.add(() -> one.calculateYHat(new double[] {0, 1}));
      }
      var results = pool.invokeAll(calls, 10, TimeUnit.SECONDS);
      for (int i = 0; i < results.size(); i++) exact(i % 2 == 0 ? TWO : 11, results.get(i).get());
    } finally {
      pool.shutdownNow();
    }
  }

  // The unmodified default similarity pool requires at least two visible processors.
  public static void main(String[] args) throws Exception {
    if (args[0].equals("ranking")) ranking();
    else controls();
  }

  private static void runCase(String name) throws Exception {
    if (Runtime.getRuntime().availableProcessors() > 1) {
      main(new String[] {name});
      return;
    }
    Set<String> cp = new LinkedHashSet<>();
    for (Class<?> t :
        List.of(KnnOrderTest.class, KNNRegression.class, SimilarityMulticore.class, Matrix.class))
      cp.add(Path.of(t.getProtectionDomain().getCodeSource().getLocation().toURI()).toString());
    Process p =
        new ProcessBuilder(
                Path.of(System.getProperty("java.home"), "bin", "java").toString(),
                "-Xmx128m",
                "-XX:ActiveProcessorCount=2",
                "-cp",
                String.join(File.pathSeparator, cp),
                KnnOrderTest.class.getName(),
                name)
            .start();
    try {
      assertTrue(p.waitFor(25, TimeUnit.SECONDS));
      assertEquals(0, p.exitValue(), () -> p.errorReader().lines().toList().toString());
    } finally {
      p.destroyForcibly();
    }
  }

  @Test
  void trainingOrder() throws Exception {
    runCase("ranking");
  }

  @Test
  void controlsAndCopies() throws Exception {
    var defaults = new ParameterKNN();
    var user = new ParameterKNN(2);
    assertEquals(3, defaults.getNeighbours());
    assertTrue(defaults.compareTo(user) > 0);
    defaults.setNeighbours(2);
    assertEquals(0, defaults.compareTo(user));
    assertEquals("2", defaults.getProperties().getProperty("Neighbours"));
    assertTrue(ParameterKNN.getHeader().contains("Neighbours"));
    assertTrue(user.toString().contains("neighbours=2"));
    runCase("controls");
  }
}
