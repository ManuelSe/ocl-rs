import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.distance.DistanceMetrics;
import com.actelion.research.calc.geometry.Triangle;
import java.util.*;
import org.junit.jupiter.api.Test;
import smile.validation.RMSE;
import smile.validation.RegressionMeasure;

class EuclideanPairsTest {
  private static final boolean PIN = true;

  @Test
  void geometry() {
    for (double s : new double[] {.25, 1, 8}) {
      var a = new double[] {3 * s, 4 * s};
      var b = new double[] {-4 * s, 3 * s};
      assertEquals(0, DistanceMetrics.getCosine(a, b));
      assertEquals(.6, DistanceMetrics.getCosine(a, new double[] {1, 0}));
      assertEquals(-1, DistanceMetrics.getCosine(a, new double[] {-3, -4}));
      assertEquals(6 * s * s, Triangle.getAreaRightTriangle(a[0], a[1]));
      assertEquals(6 * s * s, Triangle.getArea(5 * s, a[0], a[1]));
      assertEquals(6 * s * s, Triangle.getArea(a[1], 5 * s, a[0]));
    }
    assertEquals(0, Triangle.getArea(1, 2, 3));
    // Counted features AAB and ABBBCC share one A and one B.
    int[] u = {2, 1, 0}, v = {1, 3, 2};
    assertEquals(2. / 7, DistanceMetrics.getJaccard(u, v));
    assertEquals(2. / 7, DistanceMetrics.getJaccard(v, u));
    assertEquals(1, DistanceMetrics.getJaccard(v, v));
    var rmse = new RMSE();
    assertEquals("RMSE", rmse.toString());
    RegressionMeasure measure = rmse;
    assertEquals(2.5, measure.measure(new double[] {1, 0, 3, 2}, new double[] {-2, 0, 7, 2}));
    assertThrows(IllegalArgumentException.class, () -> rmse.measure(new double[2], new double[3]));
  }

  private static double[][] line(int n) {
    double[][] x = new double[n][2];
    for (int i = 0; i < n; i++) {
      int t = i % 7 - 3;
      x[i][0] = 5 + 3 * t;
      x[i][1] = -2 + 4 * t;
    }
    return x;
  }

  @Test
  void full() throws Exception {
    for (int n : new int[] {1, 2, 7, 99, 100, 101}) {
      var x = line(n);
      var dist = smile.math.Math.pdist(x);
      assertArrayEquals(line(n), x);
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
          assertEquals(5 * Math.abs(i % 7 - j % 7), dist[i][j]);
        }
    }
  }

  @Test
  void options() throws Exception {
    for (int n : new int[] {2, 7, 99, 100, 101}) {
      var x = line(n);
      boolean ignores = PIN && n < 100;
      for (boolean squared : new boolean[] {true, false})
        for (boolean half : new boolean[] {false, true}) {
          double[][] out = new double[n][n];
          for (int i = 0; i < n; i++) Arrays.fill(out[i], i + 1, n, -1.);
          smile.math.Math.pdist(x, out, squared, half);
          for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) {
              int d = 5 * Math.abs(i % 7 - j % 7);
              int expected = half && i < j && !ignores ? -1 : squared && !ignores ? d * d : d;
              assertEquals(expected, out[i][j]);
            }
          if (half) {
            double[][] packed = new double[n][];
            for (int i = 0; i < n; i++) packed[i] = new double[i + 1];
            if (ignores)
              assertThrows(
                  ArrayIndexOutOfBoundsException.class,
                  () -> smile.math.Math.pdist(x, packed, squared, true));
            else {
              smile.math.Math.pdist(x, packed, squared, true);
              for (int i = 0; i < n; i++)
                assertArrayEquals(Arrays.copyOf(out[i], i + 1), packed[i]);
            }
          }
          assertArrayEquals(line(n), x);
        }
    }
  }
}
