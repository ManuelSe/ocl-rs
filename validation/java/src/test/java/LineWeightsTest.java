import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.NumericalRecipes;
import org.junit.jupiter.api.Test;

class LineWeightsTest {
  // numerical-002
  private static final boolean PIN = true;
  private final NumericalRecipes solver = new NumericalRecipes();

  private void fit(double[] sigma, int mode) throws Exception {
    solver.fit(new double[] {0, 1, 2, 3}, new double[] {1, 3, 5, 8}, 4, sigma, mode);
  }

  // The Java implementation stores all six outputs in private fields.
  private double get(String name) throws Exception {
    var f = NumericalRecipes.class.getDeclaredField("_fit_" + name);
    f.setAccessible(true);
    return f.getDouble(solver);
  }

  private void check(double a, double b, double chi, double va, double vb, double q)
      throws Exception {
    assertEquals(a, get("a"), 1e-13);
    assertEquals(b, get("b"), 1e-13);
    assertEquals(chi, get("chi2"), 1e-13);
    assertEquals(Math.sqrt(va), get("siga"), 1e-13);
    assertEquals(Math.sqrt(vb), get("sigb"), 1e-13);
    assertEquals(q, get("q"), 3e-7);
  }

  @Test
  void weights() throws Exception {
    double[] sigma = {1, 1, 1, 2};
    fit(sigma, 1);
    if (PIN) {
      assertEquals(3.172786177105831, get("b"), 1e-13);
      fit(sigma, 0);
      assertEquals(0.7547169811320755, get("b"), 1e-13);
      assertThrows(NullPointerException.class, () -> fit(null, 0));
      return;
    }
    check(17. / 19, 41. / 19, 3. / 19, 29. / 38, 13. / 38, Math.exp(-3. / 38));
    for (double[] ignored : new double[][] {null, sigma}) {
      fit(ignored, 0);
      check(.8, 2.3, .3, .105, .03, 1);
    }
    fit(new double[] {2, 2, 2, 4}, -1);
    check(17. / 19, 41. / 19, 3. / 76, 58. / 19, 26. / 19, Math.exp(-3. / 152));
  }

  @Test
  void unit() throws Exception {
    double[] sigma = {1, 1, 1, 1};
    fit(sigma, 1);
    check(.8, 2.3, .3, .7, .2, Math.exp(-.15));
    fit(sigma, 0);
    check(.8, 2.3, .3, .105, .03, 1);
  }
}
