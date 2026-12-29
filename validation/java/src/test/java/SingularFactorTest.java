import static org.junit.jupiter.api.Assertions.*;

import org.junit.jupiter.api.Test;
import smile.math.matrix.*;

class SingularFactorTest {
  private static final boolean PIN = true;
  private static final double TOL = 128 * Math.ulp(1.0);

  private static void orthogonal(DenseMatrix q, int columns) {
    for (int i = 0; i < columns; i++)
      for (int j = 0; j < columns; j++) {
        double dot = 0;
        for (int k = 0; k < q.nrows(); k++) dot += q.get(k, i) * q.get(k, j);
        assertEquals(i == j ? 1 : 0, dot, TOL);
      }
  }

  private static void reconstruction(double[][] a, SVD s, double[] expected) {
    var u = s.getU();
    var v = s.getV();
    assertArrayEquals(expected, s.getSingularValues(), expected[0] * TOL);
    orthogonal(u, expected.length);
    orthogonal(v, expected.length);
    for (int i = 0; i < a.length; i++)
      for (int j = 0; j < a[0].length; j++) {
        double entry = 0;
        for (int k = 0; k < expected.length; k++) entry += u.get(i, k) * expected[k] * v.get(j, k);
        assertEquals(a[i][j], entry, expected[0] * TOL);
      }
  }

  @Test
  void tall() {
    for (double scale : new double[] {0x1p-10, 1, 0x1p10}) {
      // Orthogonal rows have lengths 5 and 10 before scaling.
      double[][] input = {{3 * scale, 4 * scale}, {-8 * scale, 6 * scale}, {0, 0}};
      DenseMatrix a = new JMatrix(input);
      var s = a.svd(false);
      assertNotSame(a, s.getU());
      assertEquals(3 * scale, a.get(0, 0));
      assertEquals(10 * scale, a.norm2(), 10 * scale * TOL);
      assertEquals(10 * scale, a.norm(), 10 * scale * TOL);
      assertEquals(10 * scale, s.norm(), 10 * scale * TOL);
      assertEquals(2, s.rank());
      assertEquals(0, s.nullity());
      assertEquals(2, s.condition(), 2 * TOL);
      var sigma = s.getS();
      assertEquals(3, sigma.nrows());
      assertEquals(2, sigma.ncols());
      assertEquals(5 * scale, sigma.get(1, 1), 5 * scale * TOL);
      assertEquals(0, sigma.get(2, 1));
      reconstruction(input, s, new double[] {10 * scale, 5 * scale});
      assertSame(a, a.svd(true).getU());
      double[] x = new double[2];
      s.solve(new double[] {2 * scale, -22 * scale, 7 * scale}, x);
      assertArrayEquals(new double[] {2, -1}, x, 2 * TOL);
      DenseMatrix b = new JMatrix(new double[][] {{2, 4}, {-22, 6}, {7, 0}}).mul(scale);
      s.solve(b);
      assertArrayEquals(new double[] {2, 0}, b.array()[0], 2 * TOL);
      assertArrayEquals(new double[] {-1, 1}, b.array()[1], TOL);
    }
  }

  @Test
  void rankDeficient() {
    DenseMatrix a = new JMatrix(new double[][] {{3, 4}, {0, 0}, {0, 0}});
    var s = a.svd();
    assertSame(a, s.getU());
    assertEquals(1, s.rank());
    assertEquals(1, s.nullity());
    assertEquals(Double.POSITIVE_INFINITY, s.condition());
    var r = s.range();
    assertEquals(1, r.ncols());
    assertEquals(1, Math.abs(r.get(0, 0)), TOL);
    var z = s.nullspace();
    assertEquals(1, z.ncols());
    orthogonal(z, 1);
    assertEquals(0, 3 * z.get(0, 0) + 4 * z.get(1, 0), 5 * TOL);
    double[] x = new double[2];
    s.solve(new double[] {5, 3, 2}, x);
    assertArrayEquals(new double[] {.6, .8}, x, TOL);
    assertThrows(IllegalArgumentException.class, () -> s.solve(new double[2], x));
    assertThrows(IllegalArgumentException.class, () -> s.solve(Matrix.eye(2)));
    var partial = new SVD(Matrix.eye(3, 1), Matrix.eye(2, 1), new double[] {5});
    assertEquals(5, partial.norm());
    assertThrows(IllegalStateException.class, () -> partial.rank());
    assertThrows(IllegalStateException.class, () -> partial.nullspace());
    assertThrows(IllegalStateException.class, () -> partial.solve(new double[3], x));
  }

  private static void wide(boolean compact) {
    double[][] input = {{3, 0, 4}, {0, 2, 0}};
    // For the reduced representation only two right singular vectors are supplied.
    SVD s =
        compact
            ? new SVD(
                Matrix.eye(2),
                new JMatrix(new double[][] {{.6, 0}, {0, 1}, {.8, 0}}),
                new double[] {5, 2})
            : new JMatrix(input).svd();
    reconstruction(input, s, new double[] {5, 2});
    assertEquals(2, s.rank());
    double[] b = {5, 6}, x = new double[3];
    if (PIN) {
      assertEquals(0, s.nullity());
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> s.condition());
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> s.range());
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> s.nullspace());
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> s.solve(b, x));
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> s.solve(Matrix.eye(2)));
    } else {
      assertEquals(1, s.nullity());
      assertEquals(2.5, s.condition(), 3 * TOL);
      orthogonal(s.range(), 2);
      s.solve(b, x);
      assertArrayEquals(new double[] {.6, 3, .8}, x, 3 * TOL);
      assertThrows(IllegalArgumentException.class, () -> s.solve(Matrix.eye(2)));
      if (compact) assertThrows(IllegalStateException.class, () -> s.nullspace());
      else {
        var z = s.nullspace();
        assertEquals(1, z.ncols());
        orthogonal(z, 1);
        assertEquals(0, z.get(1, 0), TOL);
        assertEquals(0, 3 * z.get(0, 0) + 4 * z.get(2, 0), 5 * TOL);
      }
    }
  }

  private static void sweep() {
    for (int m = 1; m <= 4; m++)
      for (int n = m + 1; n <= 7; n++)
        for (int variant = 0; variant < 3; variant++) {
          var a = new JMatrix(m, n);
          double[] b = new double[m], x = new double[n];
          for (int i = 0; i < m; i++) {
            a.set(i, i, i + 1);
            a.set(i, n - 1, variant + i);
            b[i] = i + 1;
          }
          // The first m columns are an invertible diagonal, hence nullity n-m.
          var s = a.svd(false);
          if (PIN) {
            assertThrows(ArrayIndexOutOfBoundsException.class, () -> s.solve(b, x));
            continue;
          }
          var z = s.nullspace();
          assertEquals(n - m, z.ncols());
          orthogonal(z, n - m);
          s.solve(b, x);
          assertArrayEquals(b, a.ax(x, new double[m]), 10 * TOL);
          for (double v : a.abmm(z).data()) assertEquals(0, v, 10 * TOL);
          assertArrayEquals(new double[n - m], z.atx(x, new double[n - m]), 10 * TOL);
        }
  }

  @Test
  void wideSystems() {
    assertAll(() -> wide(false), () -> wide(true), SingularFactorTest::sweep);
  }
}
