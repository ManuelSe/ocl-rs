import static org.junit.jupiter.api.Assertions.*;

import org.junit.jupiter.api.Test;
import smile.math.special.Erf;
import smile.stat.distribution.GaussianDistribution;

class GaussianIntegralTest {
  // Alternating power series of the defining integral on |x| <= 1.5.
  private static double integral(double x) {
    double term = x, sum = x;
    for (int i = 1; i <= 32; i++) {
      term *= -x * x / i;
      sum += term / (2 * i + 1);
    }
    return 2 * sum / Math.sqrt(Math.PI);
  }

  @Test
  void inverse() {
    var normal = new GaussianDistribution(3, 2);
    for (int i = -24; i <= 24; i++) {
      double x = i / 16., y = integral(x);
      assertEquals(y, Erf.erf(x), 2e-15);
      assertEquals(1 - y, Erf.erfc(x), 2e-15);
      assertEquals(1 - y, Erf.erfcc(x), 1.2e-7 * (1 - y));
      assertEquals(x, Erf.inverf(y), 2e-14);
      assertEquals(x, Erf.inverfc(1 - y), 2e-14);
      double t = 3 + 2 * Math.sqrt(2) * x;
      assertEquals((1 + y) / 2, normal.cdf(t), 2e-15);
      assertEquals(t, normal.quantile((1 + y) / 2), 6e-14);
    }
  }

  @Test
  void tails() {
    // Integration by parts bounds the positive complementary tail.
    for (double x : new double[] {2, 4, 8, 16, 24}) {
      double upper = Math.exp(-x * x) / (x * Math.sqrt(Math.PI));
      double p = Erf.erfc(x);
      assertTrue(p < upper);
      assertTrue(p > upper / (1 + .5 / (x * x)));
      assertEquals(x, Erf.inverfc(p), 1e-13);
    }
    assertEquals(0, Erf.erfc(Double.POSITIVE_INFINITY));
    assertEquals(2, Erf.erfc(Double.NEGATIVE_INFINITY));
    // Finite endpoint sentinels of the reference implementation.
    assertEquals(100, Erf.inverfc(0));
    assertEquals(-100, Erf.inverfc(2));
  }
}
