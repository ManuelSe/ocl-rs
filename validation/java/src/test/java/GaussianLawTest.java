import static org.junit.jupiter.api.Assertions.*;

import java.util.*;
import org.junit.jupiter.api.Test;
import smile.stat.distribution.*;

class GaussianLawTest {
  private static final boolean PIN = true;
  private static final double PEAK = 1 / Math.sqrt(2 * Math.PI);

  // Composite Simpson integration of the standard normal from zero.
  private static double probability(double z) {
    int n = 8192;
    double h = z / n, sum = 0;
    for (int i = 0; i <= n; i++) {
      double t = i * h;
      int w = i == 0 || i == n ? 1 : i % 2 == 0 ? 2 : 4;
      sum += w * Math.exp(-t * t / 2);
    }
    return .5 + PEAK * sum * h / 3;
  }

  @Test
  void locationAndScale() {
    var standard = GaussianDistribution.getInstance();
    assertSame(standard, GaussianDistribution.getInstance());
    assertEquals(0, standard.mean());
    assertEquals(1, standard.sd());
    assertEquals(1, standard.var());
    assertEquals(2, standard.npara());
    assertEquals(
        String.format(
            Locale.getDefault(Locale.Category.FORMAT), "Gaussian Distribution(%.4f, %.4f)", 0., 1.),
        standard.toString());
    for (double s : new double[] {.25, 1, 4}) {
      var g = new GaussianDistribution(3, s);
      Distribution law = g;
      assertEquals(2, law.npara());
      assertEquals(3, law.mean());
      assertEquals(s, law.sd());
      assertEquals(s * s, law.var());
      assertEquals(.5 - Math.log(PEAK) + Math.log(s), law.entropy(), 2e-15);
      assertEquals(g.entropy(), law.entropy());
      for (int i = -6; i <= 6; i++) {
        double z = i / 2., x = 3 + s * z;
        double density = PEAK * Math.exp(-z * z / 2) / s;
        assertEquals(density, law.p(x), density * 4e-15);
        assertEquals(Math.log(density), law.logp(x), 4e-15);
        assertEquals(probability(z), law.cdf(x), 2e-13);
        assertEquals(x, law.quantile(probability(z)), s * 1e-11);
        assertEquals(1, law.cdf(x) + law.cdf(6 - x), 2e-15);
      }
    }
  }

  @Test
  void likelihood() {
    AbstractDistribution g = new GaussianDistribution(-1, 2);
    Distribution d = g;
    double[] data = {-1, 1, -3};
    double p = PEAK * PEAK * PEAK / (8 * Math.E);
    assertEquals(p, g.likelihood(data), p * 3e-15);
    assertEquals(Math.log(p), g.logLikelihood(data), 2e-15);
    assertEquals(p, d.likelihood(data), p * 3e-15);
    assertEquals(Math.log(p), d.logLikelihood(data), 2e-15);
    assertEquals(1, d.likelihood(new double[0]));
    assertEquals(0, d.logLikelihood(new double[0]));
    assertArrayEquals(new double[] {-1, 1, -3}, data);
  }

  @Test
  void weightedFit() {
    var g = new GaussianDistribution(7, 2);
    double[] x = {0, 4, 100}, weights = {.25, .75, 0};
    ExponentialFamily family = g;
    var fit = family.M(x, weights);
    assertEquals(1, fit.priori);
    assertEquals(3, fit.distribution.mean());
    assertEquals(Math.sqrt(3), fit.distribution.sd());
    assertEquals(3, fit.distribution.var(), 1e-15);
    var half = g.M(x, new double[] {.125, .375, 0});
    assertEquals(.5, half.priori);
    assertEquals(3, half.distribution.mean());
    assertEquals(Math.sqrt(3), half.distribution.sd());
    assertEquals(7, g.mean());
    assertArrayEquals(new double[] {.25, .75, 0}, weights);
    assertArrayEquals(new double[] {0, 4, 100}, x);
  }

  @Test
  void boundaries() {
    var atom = new GaussianDistribution(3, 0);
    assertEquals(1, atom.p(3));
    assertEquals(0, atom.logp(3));
    assertEquals(0, atom.p(Math.nextUp(3.)));
    assertEquals(Double.NEGATIVE_INFINITY, atom.logp(2));
    assertEquals(0, atom.cdf(Math.nextDown(3.)));
    assertEquals(1, atom.cdf(3));
    assertEquals(3, atom.quantile(1));
    assertThrows(IllegalArgumentException.class, () -> atom.quantile(-.1));
    assertThrows(IllegalArgumentException.class, () -> atom.quantile(1.1));
    assertThrows(IllegalArgumentException.class, () -> new GaussianDistribution(new double[0]));
    assertThrows(IllegalArgumentException.class, () -> new GaussianDistribution(new double[] {1}));
    assertEquals(0, new GaussianDistribution(new double[] {3, 3}).sd());
  }

  private static void fittedScale() {
    for (int n : new int[] {2, 4, 8}) {
      double[] x = new double[n], w = new double[n];
      for (int i = 0; i < n; i++) {
        x[i] = i % 2 == 0 ? 1 : 3;
        w[i] = 1;
      }
      var fit = new GaussianDistribution(x);
      assertEquals(2, fit.mean());
      assertEquals(PIN ? Math.sqrt((double) n / (n - 1)) : 1, fit.sd(), 2e-15);
      assertEquals(1, fit.M(x, w).distribution.sd());
      var optimum = new GaussianDistribution(2, 1);
      if (PIN) assertTrue(fit.logLikelihood(x) < optimum.logLikelihood(x));
      else assertEquals(optimum.logLikelihood(x), fit.logLikelihood(x), 1e-13);
    }
  }

  private static void mass() {
    var atom = new GaussianDistribution(3, 0);
    for (double p : new double[] {.01, .5, .99}) {
      double q = atom.quantile(p);
      assertEquals(PIN ? 3 - 1e-10 : 3, q);
      assertEquals(PIN ? 0 : 1, atom.cdf(q));
    }
  }

  private static void units() {
    for (double scale : new double[] {1e-200, 1e200}) {
      var g = new GaussianDistribution(0, scale);
      if (PIN) assertTrue(Double.isNaN(g.logp(scale)));
      else {
        assertEquals(Math.log(PEAK) - .5 - Math.log(scale), g.logp(scale), 1e-13);
        assertEquals(PEAK * Math.exp(-.5), scale * g.p(scale), 5e-14);
        assertEquals(PEAK, scale * g.p(0), 5e-14);
      }
    }
  }

  @Test
  void fittedAndLimitingLaws() {
    assertAll(GaussianLawTest::fittedScale, GaussianLawTest::mass, GaussianLawTest::units);
  }
}
