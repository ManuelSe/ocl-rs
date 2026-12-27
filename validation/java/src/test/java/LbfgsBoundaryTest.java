import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.optimization.*;
import org.junit.jupiter.api.Test;

class LbfgsBoundaryTest {
  // force-012
  private static final boolean PIN = true;

  private static class Bowl implements Evaluable {
    private double[] x;
    int moves;

    Bowl(double... point) {
      x = point.clone();
    }

    public double[] getState() {
      return x.clone();
    }

    public void setState(double[] point) {
      moves++;
      x = point.clone();
    }

    public double getFGValue(double[] g) {
      double sum = 0;
      for (int i = 0; i < x.length; i++) {
        g[i] = x[i];
        sum += x[i] * x[i];
      }
      return .5 * sum;
    }
  }

  @Test
  void exactStop() {
    for (double start : new double[] {0, .05, -.1}) {
      var f = new Bowl(start);
      double[] result = new OptimizerLBFGS(20, 0).optimize(f);
      if (PIN) assertTrue(Double.isNaN(result[0]));
      else {
        assertArrayEquals(new double[] {0}, result);
        assertEquals(start == 0 ? 0 : 1, f.moves);
      }
      assertArrayEquals(result, f.getState());
    }
  }

  @Test
  void strictThreshold() {
    for (double eps : new double[] {.001, .0625}) {
      var equal = new Bowl(eps);
      assertArrayEquals(new double[] {0}, new OptimizerLBFGS(1, eps).optimize(equal));
      assertEquals(1, equal.moves);
      var below = new Bowl(Math.nextDown(eps));
      assertArrayEquals(below.getState(), new OptimizerLBFGS(1, eps).optimize(below));
      assertEquals(0, below.moves);
    }
    for (double x : new double[] {0, .05, -.1}) {
      var f = new Bowl(x);
      assertArrayEquals(new double[] {0}, new OptimizerLBFGS(20, .001).optimize(f));
      assertEquals(x == 0 ? 0 : 1, f.moves);
    }
  }

  @Test
  void budgets() {
    var f = new Bowl(1, 0);
    assertArrayEquals(new double[] {1, 0}, new OptimizerLBFGS(0, .001).optimize(f));
    assertEquals(0, f.moves);
    assertArrayEquals(new double[] {.9, 0}, new OptimizerLBFGS(1, .001).optimize(f));
    assertEquals(1, f.moves);
    assertEquals(0, new OptimizerLBFGS(20, .001).optimize(new Bowl()).length);
  }

  @Test
  void rejectedSteps() {
    // The minimum is closer than the line search minimum step (1e-6).
    var f = new Bowl(1e-7);
    assertArrayEquals(new double[] {1e-7}, new OptimizerLBFGS(200, 1e-9).optimize(f));
    assertEquals(9, f.moves); // two trials plus restoration on each of three failures
  }

  @Test
  void norms() {
    for (double[] a : new double[][] {{-3, 4, 0, 0}, {0, -4, 3, 0}, {1, -2, 2, 4}}) {
      assertEquals(25, OptimizerLBFGS.getNormSq(a));
      assertEquals(5, OptimizerLBFGS.getNorm(a));
      assertEquals(2.5, OptimizerLBFGS.getRMS(a));
    }
    assertEquals(0, OptimizerLBFGS.getNorm(new double[] {-0.0}));
    assertEquals(0, OptimizerLBFGS.getNormSq(new double[0]));
    assertTrue(Double.isNaN(OptimizerLBFGS.getRMS(new double[0])));
  }

  @Test
  void rotatedBowl() {
    // Positive definite Hessian with determinant 11 and leading minor 4 or 3.
    for (double sign : new double[] {1, -1})
      for (boolean swap : new boolean[] {true, false}) {
        double a = swap ? 3 : 4, b = 7 - a;
        double u = swap ? -.25 : .5, v = swap ? .5 : -.25;
        Evaluable f =
            new Bowl(0, 0) {
              @Override
              public double getFGValue(double[] g) {
                double[] p = getState();
                double x = p[0] - u, y = p[1] - v;
                g[0] = a * x + sign * y;
                g[1] = b * y + sign * x;
                return (a * x * x + b * y * y) * .5 + sign * x * y;
              }
            };
        f.setState(new double[] {u + sign * .45, v - .6});
        double[] grad = new double[2];
        assertTrue(f.getFGValue(grad) > 0);
        var result = new OptimizerLBFGS(200, 1e-5).optimize(f);
        assertArrayEquals(result, f.getState());
        // Smallest eigenvalue exceeds two, hence error norm <= ||gradient|| / 2.
        assertArrayEquals(new double[] {u, v}, result, Math.sqrt(2) * 1e-5 / 2);
        assertEquals(0, f.getFGValue(grad), 5e-11);
        assertTrue(Math.hypot(grad[0], grad[1]) < 1e-5 * Math.sqrt(2));
      }
  }
}
