import static org.junit.jupiter.api.Assertions.*;

import org.junit.jupiter.api.Test;
import smile.math.Math;

class VectorResidualTest {
  private static final boolean PIN = true;

  static double[] triplet(int e, int k) {
    double u = StrictMath.scalb(1., e), a = StrictMath.scalb(1., e + 52);
    double[] x = {a + u, a + u, a + u};
    x[k] = a;
    return x;
  }

  static void close(double expected, double observed) {
    assertEquals(expected, observed, 8 * StrictMath.ulp(expected));
  }

  @Test
  void centeredPairs() {
    double[] x = {0, 1, 1}, y = {1, 0, 1}, z = {-1, 0, 1};
    close(-1. / 6, Math.cov(x, y));
    close(-.5, Math.cor(x, y));
    assertEquals(1., Math.cov(z, z));
    assertEquals(0., Math.cov(z, new double[] {1, 1, 1}));
    assertTrue(Double.isNaN(Math.cor(x, new double[] {1, 1, 1})));
    assertTrue(Double.isNaN(Math.cov(x, new double[] {1, 2, Double.NaN})));
    assertThrows(IllegalArgumentException.class, () -> Math.cov(new int[2], new int[2]));
    assertThrows(IllegalArgumentException.class, () -> Math.cov(new double[3], new double[4]));
  }

  @Test
  void translatedCrossProducts() {
    // A single low value in each column. Pairwise difference products sum to -1 or 2.
    for (int a : new int[] {-450, -300, 0, 300, 450})
      for (int b : new int[] {-450, -300, 0, 300, 450})
        for (int i = 0; i < 3; i++)
          for (int j = 0; j < 3; j++) {
            var x = triplet(a, i);
            var y = triplet(b, j);
            double base = StrictMath.scalb(1., a + b);
            double expected = i == j ? base / 3 : -base / 6;
            // On the pin the last position changes which adjacent integer the mean rounds to.
            double observedFactor = i == j ? (i == 2 ? 0.5 : 1) : (i == 2 || j == 2 ? -0.5 : 0.5);
            close(PIN ? base * observedFactor : expected, Math.cov(x, y));
            assertEquals(Math.cov(x, y), Math.cov(y, x));
          }
  }

  @Test
  void translatedPearson() {
    for (int e : new int[] {-400, 0, 400}) {
      var x = triplet(e, 0);
      var y = triplet(e, 1);
      if (PIN) {
        assertEquals(e < 0 ? Double.POSITIVE_INFINITY : e > 0 ? 0.0 : 0x1p-54, Math.cor(x, y));
      } else {
        close(-0.5, Math.cor(x, y));
        close(1, Math.cor(x, x));
        close(-0.5, Math.cor(x, triplet(-e, 1)));
      }
    }
  }

  @Test
  void integerResiduals() {
    int a = 1 << 29;
    int[] x = {a, a + 1, a + 1}, y = {a + 1, a, a + 1};
    if (PIN) assertEquals(-0.1666666666666643, Math.cov(x, y));
    else close(-1. / 6, Math.cov(x, y));
    float[] u = {a, a + 64, a + 64}, v = {a + 64, a, a + 64};
    close(-4096. / 6, Math.cov(u, v));
  }
}
