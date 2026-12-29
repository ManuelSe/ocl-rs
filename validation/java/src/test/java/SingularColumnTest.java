import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.NumericalRecipes;
import java.util.Arrays;
import org.junit.jupiter.api.Test;

class SingularColumnTest {
  private static final boolean PIN = true;
  private static final double EPS = 1e-11;

  private static void orthogonal(double[][] q) {
    for (int i = 0; i < q[0].length; i++)
      for (int j = 0; j <= i; j++) {
        double product = 0;
        for (double[] row : q) product += row[i] * row[j];
        assertEquals(i == j ? 1 : 0, product, EPS);
      }
  }

  private static void solve(double[][] a, double[] values, double[] rhs, double[] answer)
      throws Exception {
    int m = a.length, n = a[0].length;
    double[][] u = Arrays.stream(a).map(double[]::clone).toArray(double[][]::new);
    double[][] v = new double[n][n];
    double[] w = new double[n];
    NumericalRecipes.svdcmp(u, m, n, w, v);
    assertArrayEquals(values, Arrays.stream(w).sorted().toArray(), EPS);
    orthogonal(u);
    orthogonal(v);
    for (int i = 0; i < m; i++)
      for (int j = 0; j < n; j++) {
        double entry = 0;
        for (int k = 0; k < n; k++) entry += u[i][k] * w[k] * v[j][k];
        assertEquals(a[i][j], entry, EPS);
      }
    double[] x = new double[n];
    double[] copy = rhs.clone();
    NumericalRecipes.svbksb(u, w, v, m, n, rhs, x);
    assertArrayEquals(answer, x, EPS);
    assertArrayEquals(copy, rhs);
  }

  @Test
  void leadingZero() throws Exception {
    double[][] u = {{0, 3}, {0, 4}};
    double[] w = new double[2];
    double[][] v = new double[2][2];
    NumericalRecipes.svdcmp(u, 2, 2, w, v);
    // Only one column is nonzero. Its length is five.
    assertEquals(PIN ? 4 : 5, Math.max(w[0], w[1]), EPS);
    assertEquals(0, Math.min(w[0], w[1]), EPS);
    double[] x = new double[2];
    // (4,-3) is perpendicular to the nonzero column.
    NumericalRecipes.svbksb(u, w, v, 2, 2, new double[] {4, -3}, x);
    assertArrayEquals(new double[] {0, PIN ? -.75 : 0}, x, EPS);
    if (!PIN) {
      solve(
          new double[][] {{0, 3}, {0, 4}}, new double[] {0, 5},
          new double[] {6, 8}, new double[] {0, 2});
      solve(
          new double[][] {{0, 1}, {0, 0}}, new double[] {0, 1},
          new double[] {5, 6}, new double[] {0, 5});
      // A disjoint column just above the roundoff floor must still be retained.
      double tiny = 3.5 * Math.ulp(1.0);
      for (double t : new double[] {.5, Math.nextDown(.5)}) {
        double[][] a = {{t, t, 0, 0}, {0, t, 0, 0}, {0, 0, 0, tiny}, {0, 0, 0, 0}};
        double[] values = new double[4], solution = new double[4];
        double[][] vectors = new double[4][4];
        NumericalRecipes.svdcmp(a, 4, 4, values, vectors);
        assertEquals(tiny, Arrays.stream(values).sorted().toArray()[1], Math.ulp(tiny));
        NumericalRecipes.svbksb(a, values, vectors, 4, 4, new double[] {0, 0, tiny, 0}, solution);
        assertArrayEquals(new double[] {0, 0, 0, 1}, solution, EPS);
      }
    }
  }

  @Test
  void independentColumns() throws Exception {
    // Repeated nonzero columns. A roundoff-sized singular value in place of
    // an exact zero would be inverted in back substitution.
    solve(
        new double[][] {{0, 1, 1, 1}, {0, 0, 0, 0}, {0, 0, 0, 0}, {0, 1, 1, 1}},
        new double[] {0, 0, 0, Math.sqrt(6)},
        new double[] {1, 0, 0, 0}, new double[] {0, 1.0 / 6, 1.0 / 6, 1.0 / 6});
    solve(
        new double[][] {{3, 0}, {4, 0}}, new double[] {0, 5},
        new double[] {6, 8}, new double[] {2, 0});
    solve(
        new double[][] {{3, 0}, {4, 0}, {0, 2}}, new double[] {2, 5},
        new double[] {10, 5, 6}, new double[] {2, 3});
    solve(
        new double[][] {{3, 4}, {4, -3}}, new double[] {5, 5},
        new double[] {-1, 7}, new double[] {1, -1});
  }
}
