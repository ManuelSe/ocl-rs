import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class SplineBoundaryTest {
  private static final boolean PIN = true;

  @Test
  void affine() {
    var s = new SmoothingSplineInterpolator();
    assertEquals(0, s.getLambda());
    assertNull(s.getSigma());
    var x = new double[] {-3, -1, 2, 6, 8};
    var y = Arrays.stream(x).map(k -> 4 - 2 * k).toArray();
    double[] sigma = {1, 2, .5, 3, 1};
    s.setSigma(sigma);
    assertArrayEquals(sigma, s.getSigma());
    for (double lambda : new double[] {0, .005, .1, 4}) {
      s.setLambda(lambda);
      assertEquals(lambda, s.getLambda());
      var f = s.interpolate(x, y);
      assertEquals(0, s.getResiduals());
      assertEquals(0, s.getSmoothing());
      for (double t = -4; t <= 9; t += .25) {
        assertEquals(4 - 2 * t, f.value(t), 1e-12);
        assertEquals(-2, f.derivative().value(t), 1e-12);
        assertEquals(0, f.derivative().derivative().value(t), 1e-12);
      }
    }
  }

  @Test
  void inputs() {
    var s = new SmoothingSplineInterpolator();
    double[] y = {0, 1, 0};
    assertThrows(IllegalArgumentException.class, () -> s.interpolate(new double[] {0, 1}, y));
    assertThrows(
        IllegalArgumentException.class,
        () -> s.interpolate(new double[] {0, 1}, new double[] {0, 1}));
    for (var x : List.of(new double[] {0, 1, 1}, new double[] {0, 2, 1}))
      assertThrows(IllegalArgumentException.class, () -> s.interpolate(x, y));
    s.setSigma(new double[] {1, 1});
    assertThrows(IllegalArgumentException.class, () -> s.interpolate(new double[] {0, 1, 2}, y));
    s.setSigma(null);
    var a = s.interpolate(new double[] {0, .3, 2, 4}, new double[] {.1, .2, -3.75, .3});
    assertEquals(.3, a.value(4), 1e-12);
    assertEquals(0, s.getResiduals());
  }

  @Test
  void continuity() {
    var s = new SmoothingSplineInterpolator();
    var x = new double[] {0, .7, 1.8, 2.1, 3.6, 4.9};
    var y = new double[] {1, -.4, .2, .95, 1.2, 1.65};
    for (double lambda : new double[] {0, .005, .1}) {
      s.setLambda(lambda);
      var f = s.interpolate(x, y);
      var d = f.derivative();
      var dd = d.derivative();
      for (int i = 1; i < x.length - 1; i++) {
        double t = x[i], h = 1e-5;
        if (lambda == 0) assertEquals(y[i], f.value(t), 1e-12);
        for (var curve : List.of(f, d, dd))
          assertEquals(curve.value(Math.nextDown(t)), curve.value(t), 1e-11);
        assertEquals((f.value(t + h) - f.value(t - h)) / (2 * h), d.value(t), 1e-8);
      }
    }
  }

  // interaction-006
  @Test
  void endpoint() {
    var s = new SmoothingSplineInterpolator();
    var x = new double[] {0, 1, 2};
    var y = new double[] {0, 1, 0};
    for (double lambda : new double[] {.005, .1, 1, 0}) {
      s.setLambda(lambda);
      var f = s.interpolate(x, y);
      // Half of the second derivative at the interior knot and at the right end.
      double q = -6 / (4 + 54 * lambda), end = 0;
      if (PIN) {
        // Parent includes an extra row [1-18λ, 9λ] in this system.
        double b = 1 - 18 * lambda;
        double determinant = (4 + 54 * lambda) * 9 * lambda - b * b;
        q = -54 * lambda / determinant;
        end = 6 * b / determinant;
      }
      var curvature = f.derivative().derivative();
      assertEquals(0, curvature.value(0), 1e-12);
      assertEquals(2 * q, curvature.value(1), 1e-12);
      assertEquals(2 * end, curvature.value(2), 1e-12);
      assertEquals(1 + 6 * lambda * q - 3 * lambda * end, f.value(1), 1e-12);
      assertEquals(-3 * lambda * q, f.value(0), 1e-12);
      assertEquals(-3 * lambda * q, f.value(2), 1e-12);
      assertEquals((q * q + (end - q) * (end - q)) / 9, s.getSmoothing(), 1e-12);
      if (PIN) assertNotEquals(f.value(.5), f.value(1.5), 1e-4);
      else {
        for (double t = 0; t <= 1; t += .1) {
          assertEquals(f.value(t), f.value(2 - t), 1e-12);
          assertEquals(f.derivative().value(t), -f.derivative().value(2 - t), 1e-12);
        }
      }
      var four = s.interpolate(new double[] {0, 1, 2, 3}, new double[] {0, 1, 1, 0});
      var dd = four.derivative().derivative();
      if (PIN) assertNotEquals(dd.value(1), dd.value(2), 1e-4);
      else {
        assertEquals(-6 / (5 + 18 * lambda), dd.value(1), 1e-12);
        assertEquals(dd.value(1), dd.value(2), 1e-12);
        assertEquals(0, dd.value(3), 1e-12);
      }
    }
    var uneven = s.interpolate(new double[] {0, 1, 3}, y);
    assertEquals(PIN ? 0 : -1.5, uneven.derivative().derivative().value(1), 1e-12);
    assertEquals(PIN ? -4.5 : 0, uneven.derivative().derivative().value(3), 1e-12);
  }

  // interaction-007
  @Test
  void residuals() {
    var s = new SmoothingSplineInterpolator();
    double[] x = {0, 1, 2}, y = {0, 1, 0};
    for (double[] sigma :
        List.of(new double[] {1, 1, 1}, new double[] {.5, 1, 2}, new double[] {1, 2, 0})) {
      s.setSigma(sigma);
      for (double lambda : new double[] {.005, .1, 1}) {
        s.setLambda(lambda);
        var f = s.interpolate(x, y);
        double sum = 0;
        for (int i = 0; i < x.length; i++) {
          if (sigma[i] > 0 && (!PIN || i != 2))
            sum += Math.pow((f.value(x[i]) - y[i]) / sigma[i], 2);
        }
        assertEquals(sum, s.getResiduals(), 1e-12);
        if (sigma[2] > 0) assertNotEquals(y[2], f.value(x[2]), 1e-4);
        assertEquals(0, s.interpolate(x, new double[3]).value(1));
        assertEquals(0, s.getResiduals());
        assertEquals(0, s.getSmoothing());
      }
    }
  }
}
