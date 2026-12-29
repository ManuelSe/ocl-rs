import static org.junit.jupiter.api.Assertions.*;

import java.util.*;
import java.util.concurrent.*;
import org.junit.jupiter.api.Test;
import smile.clustering.CLARANS;
import smile.data.*;
import smile.math.distance.Metric;
import smile.math.rbf.*;
import smile.util.SmileUtils;

class BasisWidthTest {
  private static final boolean PIN = true;
  private static final Metric<Integer> DISCRETE = (x, y) -> x.equals(y) ? 0. : 2.;
  private static final double AT_WIDTH = Math.exp(-.5);
  private static final double TOL = 2e-15;

  @Test
  void radial() {
    var standard = new GaussianRadialBasis();
    assertEquals(AT_WIDTH, standard.f(1));
    assertTrue(standard.toString().contains(String.format("%.4f", 1.)));
    for (double s : new double[] {1e-200, .5, 1, 8, 1e200}) {
      RadialBasisFunction f = new GaussianRadialBasis(s);
      assertEquals(1, f.f(0));
      assertEquals(AT_WIDTH, f.f(s));
      assertEquals(Math.exp(-2), f.f(2 * s));
      assertEquals(f.f(-s), f.f(s));
    }
    var features =
        new Attribute[] {
          new NumericAttribute("value"), new NominalAttribute("group", new String[] {"low", "high"})
        };
    double[][] x = {{3, 0}, {-1, 1}, {2, 1}};
    var order = SmileUtils.sort(features, x);
    assertArrayEquals(new int[] {1, 2, 0}, order[0]);
    assertNull(order[1]);
    assertArrayEquals(new double[] {3, 0}, x[0]);
  }

  @Test
  void centroidWidths() throws Exception {
    // Distinct coordinates determine all three centroids independently of order.
    var run =
        new FutureTask<Void>(
            () -> {
              smile.math.Math.setSeed(8);
              double[][] x = {{0}, {2}, {8}, {0}, {8}, {2}};
              double[][] centers = new double[3][];
              var global = SmileUtils.learnGaussianRadialBasis(x, centers);
              assertEquals(AT_WIDTH, global.f(8 / Math.sqrt(6)), TOL);
              for (int p : new int[] {1, 2, 6}) {
                var local = SmileUtils.learnGaussianRadialBasis(x, centers, p);
                assertArrayEquals(
                    new double[] {0, 2, 8},
                    Arrays.stream(centers).mapToDouble(a -> a[0]).sorted().toArray());
                for (int i = 0; i < 3; i++) {
                  double c = centers[i][0];
                  double width = p == 1 ? (c == 8 ? 6 : 2) : (c == 0 ? 5 : c == 2 ? 4 : 7);
                  assertEquals(AT_WIDTH, local[i].f(width), TOL);
                }
              }
              double[][] pairs = {{-1}, {1}, {19}, {21}};
              for (var f : SmileUtils.learnGaussianRadialBasis(pairs, new double[2][], 2.0))
                assertEquals(AT_WIDTH, f.f(2), TOL);
              assertThrows(
                  IllegalArgumentException.class,
                  () -> SmileUtils.learnGaussianRadialBasis(x, centers, 0));
              assertThrows(
                  IllegalArgumentException.class,
                  () -> SmileUtils.learnGaussianRadialBasis(x, centers, 0.));
              return null;
            });
    new Thread(run).start();
    run.get();
  }

  private static Integer[] values(int n) {
    Integer[] values = new Integer[n];
    Arrays.setAll(values, i -> i);
    return values;
  }

  @Test
  void medoids() {
    // With the discrete metric any two distinct medoids have the same loss.
    Integer[] x = values(30), centers = new Integer[2];
    for (var model :
        List.of(
            new CLARANS<>(x, DISCRETE, 2),
            new CLARANS<>(x, DISCRETE, 2, 2),
            new CLARANS<>(x, DISCRETE, 2, 2, 1))) {
      assertEquals(56, model.distortion());
      assertEquals(56, model.getMaxNeighbor());
      assertTrue(model.getNumLocalMinima() >= 1);
      assertEquals(2, model.getNumClusters());
      assertNotEquals(model.medoids()[0], model.medoids()[1]);
      for (int i = 0; i < 2; i++) assertEquals(i, model.predict(model.medoids()[i]));
      assertTrue(model.toString().contains("30 data points"));
    }
    assertEquals(AT_WIDTH, SmileUtils.learnGaussianRadialBasis(x, centers, DISCRETE).f(1), TOL);
    for (var basis : SmileUtils.learnGaussianRadialBasis(x, centers, DISCRETE, 1))
      assertEquals(AT_WIDTH, basis.f(2), TOL);
    assertThrows(IllegalArgumentException.class, () -> new CLARANS<>(x, DISCRETE, 0));
    assertThrows(
        IllegalArgumentException.class,
        () -> SmileUtils.learnGaussianRadialBasis(x, new Integer[0], DISCRETE));
    assertThrows(IllegalArgumentException.class, () -> new CLARANS<>(x, DISCRETE, 2, 0));
    assertThrows(IllegalArgumentException.class, () -> new CLARANS<>(x, DISCRETE, 2, 31));
    assertThrows(
        IllegalArgumentException.class,
        () -> SmileUtils.learnGaussianRadialBasis(x, centers, DISCRETE, 0));
    assertThrows(
        IllegalArgumentException.class,
        () -> SmileUtils.learnGaussianRadialBasis(x, centers, DISCRETE, 0.));
  }

  private static void defaults() {
    Integer[] x = values(4), centers = new Integer[2];
    assertEquals(4, new CLARANS<>(x, DISCRETE, 2, 1).distortion());
    if (PIN) {
      assertThrows(IllegalArgumentException.class, () -> new CLARANS<>(x, DISCRETE, 2));
      assertThrows(
          IllegalArgumentException.class,
          () -> SmileUtils.learnGaussianRadialBasis(x, centers, DISCRETE));
      assertThrows(
          IllegalArgumentException.class,
          () -> SmileUtils.learnGaussianRadialBasis(x, centers, DISCRETE, 1));
      assertThrows(
          IllegalArgumentException.class,
          () -> SmileUtils.learnGaussianRadialBasis(x, centers, DISCRETE, 1.));
      assertThrows(IllegalArgumentException.class, () -> new CLARANS<>(values(324), DISCRETE, 162));
    } else {
      assertEquals(4, new CLARANS<>(x, DISCRETE, 2).distortion());
      assertEquals(AT_WIDTH, SmileUtils.learnGaussianRadialBasis(x, centers, DISCRETE).f(1), TOL);
      for (var f : SmileUtils.learnGaussianRadialBasis(x, centers, DISCRETE, 1))
        assertEquals(AT_WIDTH, f.f(2), TOL);
      for (var f : SmileUtils.learnGaussianRadialBasis(x, centers, DISCRETE, 1.))
        assertEquals(1, f.f(0));
      var large = new CLARANS<>(values(324), DISCRETE, 162);
      assertEquals(324, large.getMaxNeighbor());
      assertEquals(324, large.distortion());
      var exact = new CLARANS<>(new Integer[] {0, 0, 1, 1}, DISCRETE, 2, 1, 1);
      assertEquals(0, exact.distortion());
      assertArrayEquals(new int[] {2, 2}, exact.getClusterSize());
    }
  }

  private static void widths() {
    double[][] repeated = {{0}, {0}, {0}, {0}, {0}, {10}, {10}, {10}, {10}, {10}};
    for (var f : SmileUtils.learnGaussianRadialBasis(repeated, new double[2][], 2.0)) {
      assertEquals(PIN ? Double.NaN : 1, f.f(0));
      assertEquals(PIN ? 0 : AT_WIDTH, f.f(10), TOL);
    }
    // All non-medoids tie and stay with the first center. The second is a singleton.
    var local = SmileUtils.learnGaussianRadialBasis(values(30), new Integer[2], DISCRETE, 2.);
    assertEquals(AT_WIDTH, local[0].f(2 * Math.sqrt(112. / 29)), TOL);
    assertEquals(PIN ? Double.NaN : 1, local[1].f(0));
    assertEquals(PIN ? 0 : AT_WIDTH, local[1].f(2), TOL);
  }

  @Test
  void learnedWidths() {
    assertAll(BasisWidthTest::defaults, BasisWidthTest::widths);
  }
}
