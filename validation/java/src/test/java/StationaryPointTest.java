import static org.junit.jupiter.api.Assertions.*;

import org.junit.jupiter.api.Test;
import smile.math.DifferentiableMultivariateFunction;
import smile.math.Math;

class StationaryPointTest {
  private static final boolean PIN = true;

  private static class Bowl implements DifferentiableMultivariateFunction {
    final boolean coupled;
    int values, gradients;

    Bowl(boolean coupled) {
      this.coupled = coupled;
    }

    public double f(double[] x) {
      values++;
      double a = x[0] - 1, b = x[1] + 2;
      return 5 + (coupled ? a * a + (a + 2 * b) * (a + 2 * b) : .5 * (a * a + b * b));
    }

    public double f(double[] x, double[] g) {
      gradients++;
      double a = x[0] - 1, b = x[1] + 2;
      g[0] = coupled ? 4 * a + 4 * b : a;
      g[1] = coupled ? 4 * a + 8 * b : b;
      return f(x);
    }
  }

  private static double minimize(int variant, Bowl fn, double[] x, double tol) {
    return switch (variant) {
      case 0 -> Math.min(fn, x, tol);
      case 1 -> Math.min(fn, x, tol, 40);
      case 2 -> Math.min(fn, 4, x, tol);
      default -> Math.min(fn, 4, x, tol, 40);
    };
  }

  @Test
  void shifted() {
    var fn = new Bowl(true);
    for (int i = 0; i < 4; i++) {
      double[] x = {3, 1};
      assertEquals(73, fn.f(x));
      assertEquals(5, minimize(i, fn, x, 1e-9), 1e-13);
      assertArrayEquals(new double[] {1, -2}, x, 1e-8);
      assertEquals(5, fn.f(x), 1e-13);
    }
    assertThrows(IllegalArgumentException.class, () -> Math.min(fn, 0, new double[] {3, 1}, 1e-9));
    assertThrows(IllegalStateException.class, () -> Math.min(fn, new double[] {3, 1}, 1e-9, 1));
    assertThrows(IllegalStateException.class, () -> Math.min(fn, 4, new double[] {3, 1}, 1e-9, 1));
  }

  @Test
  void exact() {
    for (int i = 0; i < 4; i++)
      for (boolean initial : new boolean[] {true, false}) {
        int variant = i;
        double[] x = initial ? new double[] {1, -2} : new double[] {3, 1};
        var fn = new Bowl(false);
        double tolerance = initial ? 1e-9 : 0;
        if (PIN) {
          var ex =
              assertThrows(
                  IllegalArgumentException.class, () -> minimize(variant, fn, x, tolerance));
          assertTrue(ex.getMessage().contains("not a descent direction"));
        } else assertEquals(5, minimize(variant, fn, x, tolerance));
        assertArrayEquals(new double[] {1, -2}, x);
        if (initial) {
          assertEquals(1, fn.values);
          assertEquals(1, fn.gradients);
        }
      }
  }
}
