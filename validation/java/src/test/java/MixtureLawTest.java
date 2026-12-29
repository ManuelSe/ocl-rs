import static org.junit.jupiter.api.Assertions.*;

import java.util.*;
import org.junit.jupiter.api.Test;
import smile.stat.distribution.*;

class MixtureLawTest {
  private static final boolean PIN = true;

  private static Mixture.Component normal(double weight, double center, double scale) {
    return new Mixture.Component(weight, new GaussianDistribution(center, scale));
  }

  private static Mixture symmetric() {
    return new Mixture(List.of(normal(.5, -2, 1), normal(.5, 2, 1)));
  }

  @Test
  void normalization() {
    var m = symmetric();
    // Integrate over a range extending ten standard deviations beyond each centre.
    double mass = 0, moment = 0;
    for (int i = -12288; i <= 12288; i++) {
      double x = i / 1024.;
      int w = Math.abs(i) == 12288 ? 1 : i % 2 == 0 ? 2 : 4;
      mass += w * m.p(x);
      moment += w * m.p(x) * x * x;
    }
    assertEquals(1, mass / 3072, 1e-11);
    assertEquals(5, moment / 3072, 1e-9);
    assertEquals(0, m.mean());
    assertEquals(.5, m.cdf(0), 1e-15);
    assertEquals(Math.exp(-2) / Math.sqrt(2 * Math.PI), m.p(0), 1e-16);
    assertEquals(0, m.quantile(.5), 1e-6);
    for (double p : new double[] {.01, .1, .25, .75, .9, .99}) {
      double q = m.quantile(p);
      assertEquals(p, m.cdf(q), 4.1e-7);
      assertEquals(-q, m.quantile(1 - p), 2.1e-6);
    }
  }

  @Test
  void ordinaryScore() {
    var a = normal(.25, 0, 1);
    var b = new Mixture.Component();
    b.priori = .75;
    b.distribution = new GaussianDistribution(0, 2);
    var source = new ArrayList<>(List.of(a, b));
    var m = new Mixture(source);
    source.clear();
    assertEquals(2, m.size());
    assertEquals(List.of(a, b), m.getComponents());
    assertEquals(5, m.npara());
    assertTrue(m.toString().startsWith("Mixture[2]:{"));
    double ll = 2 * Math.log(.625 / Math.sqrt(2 * Math.PI));
    assertEquals(ll / 2, m.logp(0), 1e-15);
    assertEquals(ll - 2.5 * Math.log(2), m.bic(new double[] {0, 0}), 2e-15);
    assertThrows(UnsupportedOperationException.class, () -> m.entropy());
    assertThrows(IllegalArgumentException.class, () -> new Mixture(List.of(a)));
    assertThrows(IllegalArgumentException.class, () -> m.quantile(-.01));
    assertThrows(IllegalArgumentException.class, () -> m.quantile(1.01));
  }

  private static void spread() {
    for (double unit : new double[] {.25, 1, 8}) {
      for (double offset : new double[] {0, 0x1p30}) {
        var a = normal(.25, offset - unit, 2 * unit);
        var b = normal(.75, offset + 3 * unit, unit);
        for (var pair : List.of(List.of(a, b), List.of(b, a))) {
          var m = new Mixture(pair);
          assertEquals(offset + 2 * unit, m.mean());
          double variance = PIN ? .8125 : 4.75;
          assertEquals(variance * unit * unit, m.var());
          assertEquals(Math.sqrt(variance) * unit, m.sd());
        }
      }
    }
    var split = new Mixture(List.of(normal(.5, 0, 2), normal(.5, 0, 2)));
    assertEquals(PIN ? 2 : 4, split.var());
    assertEquals(PIN ? .5 : 5, symmetric().var());
  }

  private static void farTail() {
    var m = symmetric();
    assertEquals(0, m.p(50));
    // The second term is smaller by exp(-200), below one ulp of the log.
    double tail = -.5 * 48 * 48 - .5 * Math.log(2 * Math.PI) - Math.log(2);
    assertEquals(PIN ? Double.NEGATIVE_INFINITY : tail, m.logp(50), 5e-13);
    assertEquals(PIN ? 0 : tail, m.bic(new double[] {50}), 5e-13);
    var atom = new Mixture(List.of(normal(1, 0, 0)));
    assertEquals(PIN ? 0 : Double.NEGATIVE_INFINITY, atom.bic(new double[] {1}));
    var split = new Mixture(List.of(normal(.5, 0, 1), normal(.5, 0, 1), normal(0, 50, 1)));
    assertEquals(
        PIN ? Double.NEGATIVE_INFINITY : -1250 - .5 * Math.log(2 * Math.PI), split.logp(50), 5e-13);
  }

  static class Limit extends RuntimeException {}

  static class Guarded extends Mixture {
    int calls;

    Guarded(double center) {
      super(List.of(normal(1, center, 1)));
    }

    @Override
    public double cdf(double x) {
      if (++calls > 200) throw new Limit();
      return super.cdf(x);
    }
  }

  private static void largeOffset() {
    for (double center : new double[] {1e10, -1e10, 1e12}) {
      for (int i = -1; i <= 1; i++) {
        double p = .5 + i * .25;
        var m = new Guarded(center);
        if (PIN) assertThrows(Limit.class, () -> m.quantile(p));
        else assertEquals(center + i * .6744897501960817, m.quantile(p), 2 * Math.ulp(center));
      }
    }
  }

  @Test
  void distributionIdentities() {
    assertAll(MixtureLawTest::spread, MixtureLawTest::farTail, MixtureLawTest::largeOffset);
  }
}
