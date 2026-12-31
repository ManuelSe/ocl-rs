import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.*;
import org.junit.jupiter.api.Test;

class MaskedCovarianceTest {
  // numerical-003
  private static final boolean PIN = true;

  private static void fit(int[] mask, double[] a, double c00, double c01, double c11)
      throws Exception {
    double[] x = {0, 1, 2, 3}, y = {1, 3, 5, 7}, sigma = {1, 1, 1, 1};
    var nr = new NumericalRecipes();
    var fn = new FittingFunction();
    double[][] cov = new double[2][2], alpha = new double[2][2];
    fn.alamda = -1;
    for (int i = 0; i < 8; i++) {
      nr.mrqmin(x, y, sigma, 4, a, mask, 2, cov, alpha, fn);
      if (i == 0) assertEquals(.0001, fn.alamda, 1e-16);
    }
    fn.alamda = 0;
    nr.mrqmin(x, y, sigma, 4, a, mask, 2, cov, alpha, fn);
    assertArrayEquals(new double[] {2, 1}, a, 1e-12);
    assertEquals(0, fn.chisq, 1e-24);
    assertArrayEquals(new double[] {c00, c01}, cov[0], 1e-14);
    assertArrayEquals(new double[] {c01, c11}, cov[1], 1e-14);
  }

  @Test
  void intercept() throws Exception {
    fit(new int[] {0, 1}, new double[] {2, 0}, PIN ? .25 : 0, 0, PIN ? 0 : .25);
  }

  @Test
  void prefix() throws Exception {
    fit(new int[] {1, 0}, new double[] {0, 1}, 1. / 14, 0, 0);
    fit(new int[] {1, 1}, new double[] {0, 0}, .2, -.3, .7);
  }
}
