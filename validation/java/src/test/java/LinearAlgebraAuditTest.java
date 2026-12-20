import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.LUDecomposition;
import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.SingularValueDecomposition;
import java.util.Arrays;
import org.junit.jupiter.api.Test;

class LinearAlgebraAuditTest {
  private static final double EPS = Math.ulp(1.0);

  private static double[][] copy(double[][] a) {
    return Arrays.stream(a).map(double[]::clone).toArray(double[][]::new);
  }

  private static double[][] transpose(double[][] a) {
    double[][] t = new double[a[0].length][a.length];
    for (int i = 0; i < a.length; i++)
      for (int j = 0; j < a[i].length; j++) t[j][i] = a[i][j];
    return t;
  }

  // Plain array products keep both the reference right-hand side and residual independent of Matrix.
  private static double[][] product(double[][] a, double[][] b) {
    assertEquals(a[0].length, b.length);
    double[][] c = new double[a.length][b[0].length];
    for (int i = 0; i < a.length; i++)
      for (int j = 0; j < b[0].length; j++)
        for (int k = 0; k < b.length; k++) c[i][j] += a[i][k] * b[k][j];
    return c;
  }

  private static double[][] diagonal(double... entries) {
    double[][] d = new double[entries.length][entries.length];
    for (int i = 0; i < entries.length; i++) d[i][i] = entries[i];
    return d;
  }

  private static double[][] identity(int n) {
    double[] ones = new double[n];
    Arrays.fill(ones, 1);
    return diagonal(ones);
  }

  private static double maxAbs(double[][] x) {
    double max = 0;
    for (double[] row : x) for (double v : row) max = Math.max(max, Math.abs(v));
    return max;
  }

  private static void close(double[][] expected, double[][] actual) {
    assertEquals(expected.length, actual.length);
    double tol = 64 * EPS * Math.max(expected.length, expected[0].length) * maxAbs(expected);
    for (int i = 0; i < expected.length; i++)
      assertArrayEquals(expected[i], actual[i], tol, "row " + i);
  }

  private static LUDecomposition factors(double[][] a) {
    int m = a.length, n = a[0].length, k = Math.min(m, n);
    Matrix input = new Matrix(copy(a));
    var lu = new LUDecomposition(input);
    assertTrue(Arrays.deepEquals(a, input.getArray()));
    int[] p = lu.getPivot();
    assertEquals(m, p.length);
    double[][] permuted = new double[m][];
    boolean[] seen = new boolean[m];
    for (int i = 0; i < m; i++) {
      assertTrue(p[i] >= 0 && p[i] < m);
      assertFalse(seen[p[i]]);
      seen[p[i]] = true;
      assertEquals((double)p[i], lu.getDoublePivot()[i]);
      permuted[i] = a[p[i]];
    }
    double[][] l = lu.getL().getArray(), u = lu.getU().getArray();
    assertEquals(m, l.length);
    assertEquals(k, l[0].length);
    assertEquals(k, u.length);
    assertEquals(n, u[0].length);
    for (int i = 0; i < k; i++) {
      assertEquals(1.0, l[i][i]);
      for (int j = 0; j < i; j++) {
        assertEquals(0.0, l[j][i]);
        assertEquals(0.0, u[i][j]);
      }
    }
    close(permuted, product(l, u));
    return lu;
  }

  @Test void pivotedFactors() {
    var lu = factors(new double[][]{{0,2}, {3,4}, {1,1}});
    assertArrayEquals(new int[]{1,0,2}, lu.getPivot());
    assertThrows(IllegalArgumentException.class, lu::det);
    lu.getPivot()[0] = 0;
    lu.getL().set(0, 0, -1);
    lu.getU().set(0, 0, -1);
    assertArrayEquals(new int[]{1,0,2}, lu.getPivot());
    assertEquals(1.0, lu.getL().get(0, 0));
    assertEquals(3.0, lu.getU().get(0, 0));
    assertFalse(factors(new double[][]{{1,2}, {2,4}, {4,8}}).isNonsingular());
    assertTrue(factors(new double[][]{{-2},{1},{4}}).isNonsingular());
    assertEquals(-6.0, factors(new double[][]{{0,2},{3,4}}).det());
  }

  @Test void wideFactors() {
    for (double[][] a : new double[][][]{
        {{1,2,3}}, {{1,2,3},{4,5,6}}, {{0,2,1,5},{3,4,8,-1}}, {{1,2,3},{1,2,3}}}) {
      var input = new Matrix(copy(a));
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> new LUDecomposition(input)); // linear-001
      assertTrue(Arrays.deepEquals(a, input.getArray()));
    }
  }

  private static void solve(double[][] a, double[][] x, double[][] b, double det) {
    var lu = factors(a);
    assertTrue(lu.isNonsingular());
    double tol = 64 * EPS * a.length * Math.abs(det);
    assertEquals(det, lu.det(), tol);
    assertEquals(det, new Matrix(a).det(), tol);
    var rhs = new Matrix(copy(b));
    double[][] actual = lu.solve(rhs).getArray();
    assertTrue(Arrays.deepEquals(b, rhs.getArray()));
    close(x, actual);
    close(b, product(a, actual));
  }

  @Test void signedRowPermutations() {
    double[][] base = {{0,2,1},{3,-1,1},{1,1,4}}, x = {{2,-3},{1,4},{-2,1}};
    double[][] rhs = {{0,9},{3,-12},{-5,5}};
    close(rhs, product(base, x));
    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) if (i != j) {
      int[] p = {i, j, 3 - i - j};
      int parity = j == (i + 1) % 3 ? 1 : -1;
      for (int flips = 0; flips < 8; flips++) for (double scale : new double[]{0.125, 1, 8}) {
        double[][] a = new double[3][3], b = new double[3][2];
        double det = -18 * parity;
        for (int r = 0; r < 3; r++) {
          double factor = ((flips & (1 << r)) == 0 ? scale : -scale);
          det *= factor;
          for (int c = 0; c < 3; c++) a[r][c] = base[p[r]][c] * factor;
          for (int c = 0; c < 2; c++) b[r][c] = rhs[p[r]][c] * factor;
        }
        solve(a, x, b, det);
      }
    }
  }

  @Test void tridiagonalSystems() {
    // Laplace expansion gives D(n) = 4 D(n-1) - D(n-2).
    int previous = 0, current = 1;
    for (int n = 1; n <= 10; n++) {
      int det = 4 * current - previous;
      previous = current;
      current = det;
      var a = new double[n][n];
      var x = new double[n][1];
      for (int i = 0; i < n; i++) {
        a[i][i] = 4;
        if (i != 0) a[i-1][i] = a[i][i-1] = -1;
        x[i][0] = (i % 2 == 0 ? 1 : -1) * (i + 1);
      }
      solve(a, x, product(a, x), det);
    }
  }

  @Test void rejectedSystems() {
    for (double[][] a : new double[][][]{{{0}}, {{1,2},{2,4}}, {{0,1,2},{0,3,4},{0,0,1}}}) {
      var lu = factors(a);
      assertFalse(lu.isNonsingular());
      assertEquals(0.0, lu.det(), 0.0);
      var e = assertThrows(RuntimeException.class, () -> lu.solve(new Matrix(identity(a.length))));
      assertEquals("Matrix is singular.", e.getMessage());
    }
    var lu = factors(identity(3));
    assertThrows(IllegalArgumentException.class, () -> lu.solve(new Matrix(identity(2))));
    assertThrows(IllegalArgumentException.class, () -> new Matrix(new double[][]{{1},{2}}).det());
  }

  private static SingularValueDecomposition spectrum(double[][] a, int rank, double... values) {
    int m = a.length, n = a[0].length;
    var svd = new SingularValueDecomposition(copy(a), null, null);
    var u = svd.getU();
    var v = svd.getV();
    var s = svd.getSingularValues();
    assertEquals(m, u.length);
    assertEquals(n, u[0].length);
    assertEquals(n, v.length);
    assertEquals(n, v[0].length);
    assertEquals(n, s.length);
    for (int i = 0; i < n; i++) {
      assertTrue(Double.isFinite(s[i]) && s[i] >= 0);
      if (i > 0) assertTrue(s[i-1] >= s[i]);
    }
    double tol = 64 * EPS * m * values[0];
    assertArrayEquals(values, s, tol);
    assertEquals(values[0], svd.norm2(), tol);
    assertEquals(rank, svd.rank());
    if (rank == n) {
      double expected = values[0] / values[n-1];
      assertEquals(expected, svd.cond(), 64 * EPS * m * expected);
    }
    close(identity(n), product(transpose(u), u));
    close(identity(n), product(transpose(v), v));
    close(a, product(product(u, diagonal(s)), transpose(v)));
    return svd;
  }

  @Test void orthogonalTransforms() {
    // Three normalized columns of a Hadamard matrix and a reflection.
    double[][] h = {{.5,.5,.5},{.5,-.5,.5},{.5,.5,-.5},{.5,-.5,-.5}};
    double[][] r = {{1,2,2},{2,1,-2},{2,-2,1}};
    for (double[] row : r) for (int j = 0; j < 3; j++) row[j] /= 3;
    close(identity(3), product(transpose(h), h));
    close(identity(3), product(transpose(r), r));
    for (int exponent : new int[]{-250, 0, 250}) {
      double scale = Math.scalb(1.0, exponent);
      double[] singular = {12 * scale, 6 * scale, 3 * scale};
      double[][] d = diagonal(singular);
      double[][] tall = product(product(h, d), r);
      spectrum(tall, 3, singular);
      for (int i = 0; i < 3; i++) tall[1][i] *= -1;
      spectrum(new double[][]{tall[3], tall[1], tall[0], tall[2]}, 3, singular);
      double[][] square = product(r, d);
      spectrum(square, 3, singular);
      spectrum(transpose(square), 3, singular);
    }
  }

  @Test void repeatedAndZeroSingularValues() {
    spectrum(new double[][]{{2,1,1},{1,2,1},{1,1,2}}, 3, 4,1,1);
    spectrum(new double[][]{{-7}}, 1, 7);
    spectrum(new double[][]{{3},{-4}}, 1, 5);
    spectrum(new double[][]{{1,2},{2,4},{2,4}}, 1, Math.sqrt(45),0);
    var deficient = spectrum(diagonal(0,3,1), 2, 3,1,0);
    assertEquals(Double.POSITIVE_INFINITY, deficient.cond());
    var zero = spectrum(new double[4][2], 0, 0,0);
    assertTrue(Double.isNaN(zero.cond()));
  }

  @Test void stableHypotenuse() {
    for (int e : new int[]{-900, 0, 900}) {
      double scale = Math.scalb(1.0, e);
      for (double sign : new double[]{-1,1}) {
        double a = sign * 3 * scale, b = 4 * scale;
        assertEquals(5 * scale, SingularValueDecomposition.hypot(a, b), Math.ulp(5 * scale));
        assertEquals(5 * scale, SingularValueDecomposition.hypot(b, a), Math.ulp(5 * scale));
      }
    }
    assertEquals(0.0, SingularValueDecomposition.hypot(0, 0));
  }
}
