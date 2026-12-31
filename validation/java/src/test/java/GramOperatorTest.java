import static org.junit.jupiter.api.Assertions.*;

import org.junit.jupiter.api.Test;
import smile.math.matrix.*;

class GramOperatorTest {
  // A matrix-free view. OCL may request vector products, never materialized products.
  private static final class View implements Matrix {
    private final Matrix m;

    View(Matrix m) { this.m = m; }
    public int nrows() { return m.nrows(); }
    public int ncols() { return m.ncols(); }
    public double get(int i, int j) { return m.get(i, j); }
    public Matrix transpose() { return new View(m.transpose()); }
    public Matrix ata() { throw new UnsupportedOperationException(); }
    public Matrix aat() { throw new UnsupportedOperationException(); }
    public double[] ax(double[] x, double[] y) { return m.ax(x, y); }
    public double[] atx(double[] x, double[] y) { return m.atx(x, y); }
    public double[] axpy(double[] x, double[] y) { return m.axpy(x, y); }
    public double[] atxpy(double[] x, double[] y) { return m.atxpy(x, y); }
    public double[] axpy(double[] x, double[] y, double b) { return m.axpy(x, y, b); }
    public double[] atxpy(double[] x, double[] y, double b) { return m.atxpy(x, y, b); }
  }

  @Test void metadata() {
    Matrix dense = Matrix.eye(2);
    Matrix view = new View(dense);
    assertFalse(view.isSymmetric());
    dense.setSymmetric(true);
    assertTrue(dense.isSymmetric());
    assertFalse(view.isSymmetric());
    assertThrows(UnsupportedOperationException.class, () -> view.setSymmetric(true));
    assertThrows(UnsupportedOperationException.class, () -> view.setSymmetric(false));
    assertEquals(2, view.trace());
    assertArrayEquals(new double[]{1, 1}, view.diag());
  }

  @Test void products() {
    for (int m = 1; m <= 7; m++)
      for (int n = 1; n <= 7; n++) {
        double[][] a = new double[m][n];
        for (int i = 0; i < m; i++)
          for (int j = 0; j < n; j++) a[i][j] = (i*11 + j*7 + i*j*3) % 13 - 6;
        Matrix dense = Matrix.newInstance(a);
        for (Matrix source : new Matrix[]{dense, new View(dense)}) {
          Matrix op = GramAccess.product(source);
          int size = Math.min(m,n);
          assertEquals(size, op.nrows());
          assertEquals(size, op.ncols());
          assertTrue(op.isSymmetric());
          assertSame(op, op.transpose());
          double[] y = new double[size];
          for (int j = 0; j < size; j++) {
            double[] x = new double[size];
            x[j] = 1;
            double[] expected = new double[size];
            for (int i = 0; i < size; i++)
              for (int k = 0; k < Math.max(m,n); k++)
                expected[i] += m >= n ? a[k][i]*a[k][j] : a[i][k]*a[j][k];
            assertSame(y, op.ax(x, y));
            assertArrayEquals(expected, y, 0.0);
            java.util.Arrays.fill(y, 17);
            assertSame(y, op.atx(x, y));
            assertArrayEquals(expected, y);
            assertEquals(1, x[j]);
          }
        }
      }
  }

  @Test void unsupported() {
    Matrix op = GramAccess.product(Matrix.eye(2));
    double[] x = {1, 2}, y = {3, 4};
    assertThrows(UnsupportedOperationException.class, () -> op.get(0, 0));
    assertThrows(UnsupportedOperationException.class, () -> op.apply(0, 0));
    assertThrows(UnsupportedOperationException.class, op::ata);
    assertThrows(UnsupportedOperationException.class, op::aat);
    assertThrows(UnsupportedOperationException.class, () -> op.axpy(x, y));
    assertThrows(UnsupportedOperationException.class, () -> op.axpy(x, y, 0.5));
    assertThrows(UnsupportedOperationException.class, () -> op.atxpy(x, y));
    assertThrows(UnsupportedOperationException.class, () -> op.atxpy(x, y, 0.5));
    assertArrayEquals(new double[]{3, 4}, y);
  }
}
