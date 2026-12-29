import static org.junit.jupiter.api.Assertions.*;

import org.junit.jupiter.api.Test;
import smile.math.matrix.*;
import smile.regression.GaussianProcessRegression;

class PositiveFactorTest {
  private static final boolean PIN = true;
  private static final double TOL = 128 * Math.ulp(1.0);

  private static GaussianProcessRegression<Double> model(double lambda) {
    return new GaussianProcessRegression<>(
        new Double[] {1., 1.}, new double[] {1, 1}, (x, y) -> x * y, lambda);
  }

  @Test
  void positive() {
    for (double scale : new double[] {0x1p-10, 1, 0x1p10}) {
      double k = scale * scale;
      DenseMatrix a = new JMatrix(new double[][] {{4 * k, 2 * k}, {2 * k, 10 * k}});
      var c = a.cholesky(false);
      DenseMatrix l = c.getL();
      assertEquals(4 * k, a.get(0, 0));
      assertEquals(2 * scale, l.get(0, 0));
      assertEquals(scale, l.get(1, 0));
      assertEquals(3 * scale, l.get(1, 1));
      assertEquals(36 * k * k, c.det());
      double[] b = {6 * k, -6 * k};
      c.solve(b);
      assertArrayEquals(new double[] {2, -1}, b);
      var inv = c.inverse();
      var rhs = Matrix.eye(2);
      c.solve(rhs);
      for (var result : new DenseMatrix[] {inv, rhs}) {
        assertArrayEquals(new double[] {10, -2}, result.copy().mul(36 * k).array()[0], 10 * TOL);
        assertArrayEquals(new double[] {-2, 4}, result.copy().mul(36 * k).array()[1], 4 * TOL);
      }
      assertSame(a, a.cholesky(true).getL());
      assertThrows(IllegalArgumentException.class, () -> c.solve(new double[1]));
    }
    assertEquals(36, new Cholesky(new JMatrix(new double[][] {{2, 0}, {1, 3}})).det());
    assertThrows(
        IllegalArgumentException.class,
        () -> new JMatrix(new double[][] {{1, 2}, {2, 1}}).cholesky());
    assertThrows(UnsupportedOperationException.class, () -> Matrix.eye(3, 2).cholesky());
    assertThrows(UnsupportedOperationException.class, () -> new Cholesky(Matrix.eye(2, 3)));
    // No numerical rank threshold. A small strictly positive pivot is accepted.
    assertEquals(0x1p-80, Matrix.diag(new double[] {1, 0x1p-80}).cholesky().det());
    assertEquals(2. / 3, model(1).predict(1.), TOL);
  }

  private static void zero(boolean first) {
    DenseMatrix a =
        new JMatrix(first ? new double[][] {{0, 0}, {0, 1}} : new double[][] {{1, 1}, {1, 1}});
    if (PIN) {
      var c = a.cholesky();
      assertFalse(Double.isFinite(c.inverse().get(0, 0)));
    } else assertThrows(IllegalArgumentException.class, () -> a.cholesky());
  }

  private static void duplicate() {
    if (PIN) assertTrue(Double.isNaN(model(0).predict(1.)));
    else assertThrows(IllegalArgumentException.class, () -> model(0));
  }

  private static void gram() {
    // A'A = diag(1,4), whose lower triangular factor is diag(1,2).
    var a = new JMatrix(new double[][] {{1, 0}, {0, 2}, {0, 0}});
    var chol = a.svd().CholeskyOfAtA();
    assertEquals(PIN ? 16 : 4, chol.det());
    double[] b = {1, 4};
    chol.solve(b);
    assertArrayEquals(new double[] {1, PIN ? .25 : 1}, b);
    SVD wide = new JMatrix(new double[][] {{1, 0, 0}, {0, 1, 0}}).svd();
    if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> wide.CholeskyOfAtA());
    else assertThrows(IllegalArgumentException.class, () -> wide.CholeskyOfAtA());
    if (!PIN) {
      // Independent non-diagonal control. The determinant is the squared area.
      var c = new JMatrix(new double[][] {{2, 1}, {0, 3}}).svd().CholeskyOfAtA();
      assertEquals(36, c.det(), 36 * TOL);
      double[] rhs = {6, -6};
      c.solve(rhs);
      assertArrayEquals(new double[] {2, -1}, rhs, 2 * TOL);
    }
  }

  @Test
  void gramAndZeroPivots() {
    assertAll(
        () -> zero(true),
        () -> zero(false),
        PositiveFactorTest::duplicate,
        PositiveFactorTest::gram);
  }
}
