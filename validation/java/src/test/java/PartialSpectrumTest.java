import static org.junit.jupiter.api.Assertions.*;

import java.util.concurrent.FutureTask;
import org.junit.jupiter.api.Test;
import smile.math.matrix.*;

class PartialSpectrumTest {
  private static final boolean PIN = true;
  private static final double EPS = 1e-10;

  // Seed the thread-local generator without changing the runner's random stream.
  private static void seeded(Runnable check) throws Exception {
    var task = new FutureTask<Void>(check, null);
    new Thread(task).start();
    task.get();
  }

  private static void unit(Matrix v, int k) {
    for (int i = 0; i <= k; i++) {
      double product = 0;
      for (int row = 0; row < v.nrows(); row++) product += v.get(row, i) * v.get(row, k);
      assertEquals(i == k ? 1 : 0, product, EPS);
    }
  }

  private static void eigenpairs(Matrix a, EVD fit, double... expected) {
    assertArrayEquals(expected, fit.getRealEigenValues(), EPS);
    Matrix vectors = fit.getEigenVectors();
    assertEquals(a.ncols(), vectors.nrows());
    for (int i = 0; i < expected.length; i++) {
      unit(vectors, i);
      for (int j = 0; j < a.nrows(); j++) {
        double av = 0;
        for (int k = 0; k < a.ncols(); k++) av += a.get(j, k) * vectors.get(k, i);
        assertEquals(expected[i] * vectors.get(j, i), av, EPS);
      }
    }
  }

  private static void singular(Matrix a, SVD fit, double... expected) {
    assertArrayEquals(expected, fit.getSingularValues(), EPS);
    Matrix u = fit.getU(), v = fit.getV();
    assertEquals(a.nrows(), u.nrows());
    assertEquals(a.ncols(), v.nrows());
    for (int i = 0; i < expected.length; i++) {
      unit(u, i);
      unit(v, i);
      for (int j = 0; j < a.nrows(); j++) {
        double av = 0;
        for (int k = 0; k < a.ncols(); k++) av += a.get(j, k) * v.get(k, i);
        assertEquals(expected[i] * u.get(j, i), av, EPS);
      }
      for (int j = 0; j < a.ncols(); j++) {
        double atu = 0;
        for (int k = 0; k < a.nrows(); k++) atu += a.get(k, j) * u.get(k, i);
        assertEquals(expected[i] * v.get(j, i), atu, EPS);
      }
    }
  }

  @Test
  void symmetric() throws Exception {
    seeded(
        () -> {
          smile.math.Math.setSeed(5);
          Matrix a = new JMatrix(new double[][] {{4, 1, 0}, {1, 4, 0}, {0, 0, 2}});
          assertThrows(IllegalArgumentException.class, () -> Lanczos.eigen(a, 2));
          a.setSymmetric(true);
          eigenpairs(a, Lanczos.eigen(a, 2), 5, 3);
          eigenpairs(a, Lanczos.eigen(a, 2, 1e-9, 40), 5, 3);
          eigenpairs(a, a.eigen(2), 5, 3);
          eigenpairs(a, a.eigen(2, 1e-9, 40), 5, 3);
          assertThrows(IllegalArgumentException.class, () -> Lanczos.eigen(a, 0));
          assertThrows(IllegalArgumentException.class, () -> Lanczos.eigen(a, 4));
          assertThrows(IllegalArgumentException.class, () -> Lanczos.eigen(a, 2, 0, 40));
          assertThrows(
              IllegalArgumentException.class,
              () -> Lanczos.eigen(new JMatrix(new double[][] {{1, 2}}), 1));
        });
  }

  @Test
  void triples() throws Exception {
    seeded(
        () -> {
          smile.math.Math.setSeed(8);
          for (double[][] data :
              new double[][][] {{{3, 0}, {4, 0}, {0, 2}}, {{3, 4, 0}, {0, 0, 2}}}) {
            Matrix a = new JMatrix(data);
            singular(a, a.svd(1), 5);
            singular(a, a.svd(2, 1e-9, 40), 5, 2);
          }
        });
  }

  @Test
  void exactResidual() throws Exception {
    seeded(
        () -> {
          for (int seed : new int[] {1, 2, 3}) {
            for (double[][] data : new double[][][] {{{4}}, {{1, 0}, {0, 0}}}) {
              Matrix a = new JMatrix(data);
              a.setSymmetric(true);
              smile.math.Math.setSeed(seed);
              if (PIN && seed != 2)
                assertThrows(IllegalStateException.class, () -> Lanczos.eigen(a, 1));
              else eigenpairs(a, Lanczos.eigen(a, 1), a.get(0, 0));
            }
            for (double[][] data : new double[][][] {{{2}}, {{2}, {0}}, {{2, 0}}}) {
              Matrix a = new JMatrix(data);
              smile.math.Math.setSeed(seed);
              if (PIN && seed != 2) assertThrows(IllegalStateException.class, () -> a.svd(1));
              else singular(a, a.svd(1), 2);
            }
          }
          Matrix zero = new JMatrix(new double[][] {{0, 0}, {0, 0}});
          zero.setSymmetric(true);
          assertThrows(IllegalStateException.class, () -> Lanczos.eigen(zero, 1));
        });
  }
}
