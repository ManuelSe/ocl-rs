import static org.junit.jupiter.api.Assertions.*;

import java.util.Arrays;
import org.junit.jupiter.api.Test;
import smile.math.matrix.*;

class MatrixProductTest {
  private static void check(double[][] expected, Matrix actual) {
    assertEquals(expected.length, actual.nrows());
    assertEquals(expected[0].length, actual.ncols());
    for (int i = 0; i < expected.length; i++)
      for (int j = 0; j < expected[i].length; j++) assertEquals(expected[i][j], actual.get(i, j));
  }

  private static double[][] sample(int rows, int cols, int salt) {
    double[][] a = new double[rows][cols];
    for (int i = 0; i < rows; i++)
      for (int j = 0; j < cols; j++) a[i][j] = ((3 * i + 5 * j + 2 * i * j + salt) % 11) - 5;
    return a;
  }

  private static double[][] transpose(double[][] a) {
    double[][] b = new double[a[0].length][a.length];
    for (int i = 0; i < a.length; i++) for (int j = 0; j < a[i].length; j++) b[j][i] = a[i][j];
    return b;
  }

  // Each term is an integer outer product. All partial sums are exactly representable.
  private static double[][] product(double[][] a, double[][] b) {
    long[][] totals = new long[a.length][b[0].length];
    for (int k = 0; k < b.length; k++)
      for (int j = 0; j < b[k].length; j++)
        for (int i = 0; i < a.length; i++) totals[i][j] += (long) a[i][k] * (long) b[k][j];
    return Arrays.stream(totals)
        .map(t -> Arrays.stream(t).asDoubleStream().toArray())
        .toArray(double[][]::new);
  }

  @Test
  void rectangularProducts() {
    for (int m = 1; m <= 4; m++)
      for (int n = 1; n <= 4; n++)
        for (int p = 1; p <= 4; p++) {
          var a = sample(m, n, 4);
          var b = sample(n, p, 1);
          var expected = product(a, b);
          JMatrix left = new JMatrix(a), right = new JMatrix(b);
          JMatrix ab = left.abmm(right);
          check(expected, ab);
          check(expected, left.abtmm(new JMatrix(transpose(b))));
          check(expected, new JMatrix(transpose(a)).atbmm(right));
          MatrixMultiplication<DenseMatrix, DenseMatrix> op = left;
          check(expected, op.abmm(right));
          check(expected, op.abtmm(right.transpose()));
          check(product(transpose(a), a), op.atbmm(left));
          check(transpose(expected), right.transpose().abmm(left.transpose()));
          ab.set(0, 0, 999);
          check(a, left);
          check(b, right);
        }
  }

  @Test
  void gramProducts() {
    double[][] a = {{1, 2, -1}, {3, 0, 2}};
    double[][] rows = {{6, 1}, {1, 13}};
    double[][] cols = {{10, 2, 5}, {2, 4, -2}, {5, -2, 5}};
    JMatrix j = new JMatrix(a);
    DenseMatrix d = j;
    Matrix m = d;
    check(rows, j.aat());
    check(cols, j.ata());
    check(rows, d.aat());
    check(cols, d.ata());
    check(rows, m.aat());
    check(cols, m.ata());
    check(transpose(a), m.transpose());
    assertEquals(19, m.aat().trace());
    assertEquals(19, m.ata().trace());
    // x=(2,-1,1) gives Ax=(-1,8), so x' A' A x = 65.
    assertEquals(65, d.ata().xax(new double[] {2, -1, 1}));
    assertThrows(IllegalArgumentException.class, () -> d.xax(new double[] {2, -1}));
    assertThrows(IllegalArgumentException.class, () -> d.ata().xax(new double[] {2, -1}));
    assertThrows(IllegalArgumentException.class, () -> d.ata().xax(new double[] {2, -1, 1, 0}));
  }

  @Test
  void projection() {
    // L' L = diag(2,4). Its inverse is known, so no decomposition is needed.
    DenseMatrix l = Matrix.newInstance(new double[][] {{1, 0}, {1, 0}, {0, 2}});
    var inv = Matrix.diag(new double[] {.5, .25});
    check(new double[][] {{2, 0}, {0, 4}}, l.ata());
    var k = l.abmm(inv).abtmm(l);
    double[][] projection = {{.5, .5, 0}, {.5, .5, 0}, {0, 0, 1}};
    check(projection, k);
    check(projection, k.abmm(k));
    check(projection, k.transpose());
    assertArrayEquals(new double[] {3, 3, -5}, k.ax(new double[] {2, 4, -5}, new double[3]));
    assertEquals(2, k.trace());
  }

  @Test
  void identityAndStorage() {
    Matrix square = Matrix.eye(3);
    assertFalse(square.isSymmetric());
    square.setSymmetric(true);
    assertTrue(square.isSymmetric());
    JMatrix j = new JMatrix(new double[][] {{2, 1}, {1, 2}});
    assertFalse(j.isSymmetric());
    j.setSymmetric(true);
    var copy = j.copy();
    copy.set(0, 1, 0);
    assertTrue(copy.isSymmetric()); // The caller owns this hint.
    assertEquals(1, j.get(0, 1));
    check(new double[][] {{1, 0, 0}, {0, 1, 0}}, Matrix.eye(2, 3));
    check(new double[][] {{1, 0}, {0, 1}, {0, 0}}, Matrix.eye(3, 2));
    assertEquals(0, Matrix.zeros(2, 3).sum());
    assertEquals(6, Matrix.ones(2, 3).sum());
    assertEquals(-12, Matrix.newInstance(2, 3, -2).sum());
    check(new double[][] {{2}, {-1}}, Matrix.newInstance(new double[] {2, -1}));
    check(
        new double[][] {{2}, {-1}, {0}},
        Matrix.eye(3, 2).abmm(Matrix.newInstance(new double[] {2, -1})));
    var large = new JMatrix(8, 9, 1);
    assertEquals(large.toString(false), large.toString());
    assertEquals(8, large.toString().lines().count());
    assertTrue(large.toString().contains("..."));
    assertFalse(large.toString(true).contains("..."));
  }

  @Test
  void dimensions() {
    var a = new JMatrix(2, 3, 2);
    var sameSize = new JMatrix(2, 3, 4);
    var transposed = new JMatrix(3, 2, 4);
    assertThrows(IllegalArgumentException.class, () -> a.abmm(sameSize));
    assertThrows(IllegalArgumentException.class, () -> a.abtmm(transposed));
    assertThrows(IllegalArgumentException.class, () -> a.atbmm(transposed));
    assertEquals(12, a.sum());
    assertEquals(24, sameSize.sum());
    assertEquals(24, transposed.sum());
    check(new double[][] {{0, 0, 0}, {0, 0, 0}}, new JMatrix(2, 0).abmm(new JMatrix(0, 3)));
    assertEquals(0, new JMatrix(0, 3).abmm(transposed).nrows());
    assertEquals(0, a.abmm(new JMatrix(3, 0)).ncols());
  }

  private static void output(double[] expected, double[] y, double[] result) {
    assertSame(y, result);
    assertArrayEquals(expected, y);
  }

  @Test
  void vectors() {
    // These vectors give Ax = (1,12) and A'v = (1,-4,4).
    var a = new JMatrix(new double[][] {{1, 2, -1}, {3, 0, 2}});
    Matrix base = a;
    double[] x = {2, 1, 3}, v = {-2, 1}, start = {4, -5}, seed = {4, -5, 7};
    double[] y;
    y = start.clone();
    output(new double[] {1, 12}, y, a.ax(x, y));
    y = start.clone();
    output(new double[] {5, 7}, y, a.axpy(x, y));
    y = start.clone();
    output(new double[] {-7, 22}, y, a.axpy(x, y, -2));
    y = seed.clone();
    output(new double[] {1, -4, 4}, y, a.atx(v, y));
    y = seed.clone();
    output(new double[] {5, -9, 11}, y, a.atxpy(v, y));
    y = seed.clone();
    output(new double[] {-7, 6, -10}, y, a.atxpy(v, y, -2));
    y = start.clone();
    output(new double[] {1, 12}, y, base.ax(x, y));
    y = start.clone();
    output(new double[] {5, 7}, y, base.axpy(x, y));
    y = start.clone();
    output(new double[] {-7, 22}, y, base.axpy(x, y, -2));
    y = seed.clone();
    output(new double[] {1, -4, 4}, y, base.atx(v, y));
    y = seed.clone();
    output(new double[] {5, -9, 11}, y, base.atxpy(v, y));
    y = seed.clone();
    output(new double[] {-7, 6, -10}, y, base.atxpy(v, y, -2));
    assertArrayEquals(new double[] {2, 1, 3}, x);
    assertArrayEquals(new double[] {-2, 1}, v);
  }

  @Test
  void vectorBufferObservations() {
    // These are implementation observations outside the dimension-matched, disjoint cases.
    JMatrix j = new JMatrix(new double[][] {{1, 2}, {3, 4}});
    double[] y = {5, 6, 7};
    output(new double[] {12, 18, 7}, y, j.axpy(new double[] {2}, y, 2));
    output(new double[] {2, 6, 0}, y, j.ax(new double[] {2}, y));
    output(new double[] {2, 4, 0}, y, j.atx(new double[] {2}, y));
    double[] xy = {2, 3};
    output(new double[] {0, 0}, xy, j.ax(xy, xy));
    double[] independent = {2, 3};
    assertArrayEquals(new double[] {8, 18}, j.ax(independent, new double[2]));
  }
}
