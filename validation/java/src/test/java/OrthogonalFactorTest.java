import static org.junit.jupiter.api.Assertions.*;

import org.junit.jupiter.api.Test;
import smile.math.matrix.*;

class OrthogonalFactorTest {
  private static final double TOL = 128 * Math.ulp(1.0);

  private static void check(double[][] expected, DenseMatrix actual, double scale) {
    assertEquals(expected.length, actual.nrows());
    for (int i = 0; i < expected.length; i++)
      assertArrayEquals(expected[i], actual.array()[i], scale * TOL);
  }

  @Test
  void leastSquares() {
    // Columns span vectors of form (x,y,x+y). Residual (1,1,-1) is orthogonal to both.
    for (double k : new double[] {0x1p-10, 1, 0x1p10}) {
      double[][] a = {{k, 0}, {0, k}, {k, k}};
      DenseMatrix m = new JMatrix(a);
      var qr = m.qr(false);
      assertFalse(qr.isSingular());
      var q = qr.getQ();
      var r = qr.getR();
      check(a, m, k);
      check(a, q.abmm(r), k);
      check(new double[][] {{1, 0}, {0, 1}}, q.ata(), 1);
      assertEquals(0, r.get(1, 0));
      var chol = qr.CholeskyOfAtA();
      check(new double[][] {{2 * k * k, k * k}, {k * k, 2 * k * k}}, chol.getL().aat(), 2 * k * k);
      assertEquals(3 * k * k * k * k, chol.det(), 3 * k * k * k * k * TOL);
      double[] b = {3 * k, 0, 0}, x = new double[2];
      qr.solve(b, x);
      assertArrayEquals(new double[] {2, -1}, x, 2 * TOL);
      assertArrayEquals(new double[] {3 * k, 0, 0}, b);
      var rhs = new JMatrix(new double[][] {{3 * k, 0}, {0, k}, {0, k}});
      qr.solve(rhs);
      assertArrayEquals(new double[] {2, 0}, rhs.array()[0], 2 * TOL);
      assertArrayEquals(new double[] {-1, 1}, rhs.array()[1], TOL);
      check(a, m.qr(true).getQ().abmm(r), k);
      assertNotEquals(k, m.get(0, 0));
    }
  }

  @Test
  void deficientQr() {
    var diagonal = new JMatrix(new double[][] {{2, 0}, {0, 3}}).qr();
    check(new double[][] {{4, 0}, {0, 9}}, diagonal.CholeskyOfAtA().getL().aat(), 9);
    DenseMatrix a = new JMatrix(new double[][] {{1, 0}, {0, 0}, {1, 0}});
    var qr = a.qr();
    assertTrue(qr.isSingular());
    assertThrows(RuntimeException.class, () -> qr.solve(new double[3], new double[2]));
    assertThrows(RuntimeException.class, () -> qr.solve(Matrix.eye(3)));
    assertThrows(IllegalArgumentException.class, () -> qr.solve(new double[2], new double[2]));
    // Two sign-flip reflectors and a negative R diagonal give diag(2,3).
    var known = new QR(Matrix.diag(new double[] {2, 2}), new double[] {-2, -3}, false);
    check(new double[][] {{2, 0}, {0, 3}}, known.getQ().abmm(known.getR()), 3);
  }

  private static void eigenCheck(
      DenseMatrix a, EVD ev, double[] real, double[] imag, double scale) {
    assertArrayEquals(real, ev.getEigenValues(), scale * TOL);
    assertArrayEquals(real, ev.getRealEigenValues(), scale * TOL);
    assertArrayEquals(imag, ev.getImagEigenValues(), scale * TOL);
    DenseMatrix v = ev.getEigenVectors();
    check(a.abmm(v).array(), v.abmm(ev.getD()), scale);
    for (double norm : v.ata().diag()) assertTrue(norm > 0);
  }

  @Test
  void symmetric() {
    for (double k : new double[] {0x1p-10, 1, 0x1p10}) {
      double[][] a = {{2 * k, k}, {k, 2 * k}};
      DenseMatrix m = new JMatrix(a);
      m.setSymmetric(true);
      var ev = m.eigen(false);
      eigenCheck(m, ev, new double[] {3 * k, k}, new double[2], 3 * k);
      var v = ev.getEigenVectors();
      check(new double[][] {{1, 0}, {0, 1}}, v.ata(), 1);
      check(a, v.abmm(ev.getD()).abtmm(v), 3 * k);
      assertArrayEquals(new double[] {3 * k, k, 0, 0}, m.eig(false), 3 * k * TOL);
      check(a, m, 2 * k);
      assertSame(m, m.eigen(true).getEigenVectors());
    }
    DenseMatrix repeated = Matrix.diag(new double[] {2, 3, 3});
    repeated.setSymmetric(true);
    eigenCheck(repeated, repeated.eigen(false), new double[] {3, 3, 2}, new double[3], 3);
    check(new double[][] {{3, 0}, {0, 1}}, new EVD(Matrix.eye(2), new double[] {3, 1}).getD(), 3);
  }

  @Test
  void nonsymmetric() {
    double[][] real = {{2, 3}, {0, 5}}, rotation = {{2, -3}, {3, 2}};
    var a = new JMatrix(real);
    eigenCheck(a, a.copy().eigen(), new double[] {5, 2}, new double[2], 5);
    assertArrayEquals(new double[] {5, 2, 0, 0}, a.eig(), 5 * TOL);
    DenseMatrix b = new JMatrix(rotation);
    eigenCheck(new JMatrix(rotation), b.eigen(), new double[] {2, 2}, new double[] {3, -3}, 3);
    assertArrayEquals(new double[] {2, 2, 3, -3}, new JMatrix(rotation).eig(true), 3 * TOL);
    check(
        new double[][] {{2, 3}, {-3, 2}},
        new EVD(Matrix.eye(2), new double[] {2, 2}, new double[] {3, -3}).getD(),
        3);
    assertThrows(IllegalArgumentException.class, () -> Matrix.eye(3, 2).eig());
    assertThrows(IllegalArgumentException.class, () -> Matrix.eye(3, 2).eigen());
  }
}
