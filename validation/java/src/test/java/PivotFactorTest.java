import static org.junit.jupiter.api.Assertions.*;

import org.junit.jupiter.api.Test;
import smile.math.matrix.*;

class PivotFactorTest {
  private static final boolean PIN = true;
  private static final double[][] A = {{0, 2}, {1, 3}};

  private static void rows(double[][] expected, DenseMatrix result) {
    assertEquals(expected.length, result.nrows());
    for (int i = 0; i < expected.length; i++)
      assertArrayEquals(expected[i], result.array()[i], 0.0);
  }

  @Test
  void solves() {
    var a = new JMatrix(A);
    var lu = a.lu();
    rows(new double[][] {{1, 3}, {0, 2}}, a);
    assertEquals(-2, lu.det());
    assertFalse(lu.isSingular());
    double[] v = {4, 7};
    lu.solve(v);
    assertArrayEquals(new double[] {1, 2}, v);
    var rhs = Matrix.eye(2);
    lu.solve(rhs);
    rows(new double[][] {{-1.5, 1}, {.5, 0}}, rhs);
    assertThrows(IllegalArgumentException.class, () -> lu.solve(new double[1]));
    DenseMatrix singular = new JMatrix(new double[][] {{1, 2}, {2, 4}});
    var bad = singular.lu(false);
    assertTrue(bad.isSingular());
    assertEquals(0, bad.det(), 0.0);
    assertThrows(RuntimeException.class, () -> bad.solve(new double[2]));
    assertThrows(RuntimeException.class, () -> bad.inverse());
    DenseMatrix triangular = new JMatrix(new double[][] {{2, 1}, {0, 4}});
    rows(new double[][] {{.5, -.125}, {0, .25}}, triangular.inverse());
    assertThrows(UnsupportedOperationException.class, () -> Matrix.eye(3, 2).inverse());
  }

  private static void inverse() {
    DenseMatrix a = new JMatrix(A);
    double[][] expected =
        PIN ? new double[][] {{1, -1.5}, {0, .5}} : new double[][] {{-1.5, 1}, {.5, 0}};
    rows(expected, a.lu(false).inverse());
    rows(expected, a.inverse());
    rows(A, a);
    rows(expected, a.inverse(true));
    rows(new double[][] {{1, 3}, {0, 2}}, a);
  }

  private static void permutation(int[] p) {
    int n = p.length, inversions = 0, moved = 0;
    double[][] a = new double[n][n];
    for (int i = 0; i < n; i++) {
      a[p[i]][i] = 1;
      if (i != p[i]) moved++;
      for (int j = 0; j < i; j++) if (p[j] > p[i]) inversions++;
    }
    int sign = inversions % 2 == 0 ? 1 : -1;
    var lu = new LU(Matrix.eye(n), p, false);
    assertEquals(PIN ? (moved % 2 == 0 ? 1 : -1) : sign, lu.det());
    assertEquals(sign, new LU(Matrix.eye(n), p, sign, false).det());
    var direct = new JMatrix(a).lu();
    assertEquals(sign, direct.det());
    var inv = direct.inverse();
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++)
        assertEquals((PIN ? p[p[i]] : p[i]) == j ? 1 : 0, inv.get(i, j), 0.0);
  }

  private static void wide() {
    DenseMatrix a = new JMatrix(new double[][] {{1, 2, 3}, {2, 6, 8}});
    if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> a.lu());
    else {
      var lu = a.lu();
      rows(new double[][] {{2, 6, 8}, {.5, -1, -1}}, a);
      assertFalse(lu.isSingular());
      assertThrows(IllegalArgumentException.class, () -> lu.det());
      assertThrows(IllegalArgumentException.class, () -> lu.inverse());
    }
  }

  private static int visit(int[] p, int i) {
    if (i == p.length) {
      permutation(p);
      return 1;
    }
    int count = 0;
    for (int j = i; j < p.length; j++) {
      int x = p[i];
      p[i] = p[j];
      p[j] = x;
      count += visit(p, i + 1);
      p[j] = p[i];
      p[i] = x;
    }
    return count;
  }

  private static void allPermutations() {
    int count = 0;
    for (int n = 1; n <= 6; n++)
      count += visit(java.util.stream.IntStream.range(0, n).toArray(), 0);
    assertEquals(873, count);
  }

  @Test
  void rowPermutations() {
    assertAll(PivotFactorTest::inverse, PivotFactorTest::allPermutations, PivotFactorTest::wide);
  }
}
