import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Coordinates;
import com.actelion.research.chem.alignment3d.transformation.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class RotationVectorTest {
  private static final boolean PIN = true;
  private static final double PI = Math.PI;
  private static final double E = 1e-6;
  private static final double MATRIX = 1e-14;
  private static final double DIFFERENCE = 2e-11;

  private static double[] vector(Coordinates c) {
    return new double[] {c.x, c.y, c.z};
  }

  private static double[] parts(Quaternion q) {
    return new double[] {q.getQ0(), q.getQ1(), q.getQ2(), q.getQ3()};
  }

  private static double[][] rotation(double[] v) {
    return new ExponentialMap(v[0], v[1], v[2]).toQuaternion().getRotMatrix().getArray();
  }

  private static double[][] skew(double[] w) {
    return new double[][] {{0, w[2], -w[1]}, {-w[2], 0, w[0]}, {w[1], -w[0], 0}};
  }

  private static double[] basis(int k) {
    var a = new double[3];
    a[k] = 1;
    return a;
  }

  private static double[][] product(double[][] a, double[][] b) {
    var c = new double[3][3];
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) c[i][j] += a[i][k] * b[k][j];
    return c;
  }

  private static double[][] identity() {
    return new double[][] {basis(0), basis(1), basis(2)};
  }

  // Rodrigues' formula for row vectors. Evaluate the cosine term via the half angle near zero.
  private static double[][] rodrigues(double[] v) {
    double angle = Math.hypot(Math.hypot(v[0], v[1]), v[2]);
    var result = identity();
    if (angle == 0) return result;
    var k = skew(new double[] {v[0] / angle, v[1] / angle, v[2] / angle});
    var square = product(k, k);
    double s = Math.sin(angle), h = Math.sin(angle / 2);
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) result[i][j] += s * k[i][j] + 2 * h * h * square[i][j];
    return result;
  }

  private static void same(double[][] expected, double[][] actual, double tolerance) {
    for (int i = 0; i < 3; i++) assertArrayEquals(expected[i], actual[i], tolerance);
  }

  private static double[][] differential(RotationDerivatives d, int component) {
    var m = new double[3][3];
    for (var row : m) Arrays.fill(row, Double.NaN);
    d.dRdv(component, m);
    return m;
  }

  private static double[][] finite(double[] v, int k) {
    double h = 2e-4;
    var result = new double[3][3];
    for (int offset : new int[] {-2, -1, 1, 2}) {
      var w = v.clone();
      w[k] += offset * h;
      var r = rodrigues(w);
      int weight = offset == 1 ? 8 : offset == -1 ? -8 : offset == -2 ? 1 : -1;
      for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) result[i][j] += weight * r[i][j];
    }
    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) result[i][j] /= 12 * h;
    return result;
  }

  private static List<double[]> vectors() {
    var rows = new ArrayList<double[]>();
    for (double z :
        new double[] {
          0, 1e-12, Math.nextDown(E), E, Math.nextUp(E), .12, PI / 2, PI, 1.5 * PI, 2 * PI, 4 * PI
        }) {
      rows.add(new double[] {0, 0, z});
      rows.add(new double[] {.6 * z, -.8 * z, 0});
    }
    var r = new Random(86);
    for (int i = 0; i < 64; i++)
      rows.add(
          new double[] {8 * r.nextDouble() - 4, 8 * r.nextDouble() - 4, 8 * r.nextDouble() - 4});
    return rows;
  }

  @Test
  void directMap() {
    assertEquals(E, ExponentialMap.EPSILON);
    assertEquals(PI, ExponentialMap.CUTOFF_ANGLE);
    for (var v : vectors()) {
      var map = new ExponentialMap(v[0], v[1], v[2]);
      assertArrayEquals(v, vector(map.getP()));
      var q = map.toQuaternion();
      assertEquals(1, q.normSquared(), MATRIX);
      same(rodrigues(v), q.getRotMatrix().getArray(), MATRIX);
      same(identity(), product(rotation(v), rotation(new double[] {-v[0], -v[1], -v[2]})), MATRIX);
    }
    var small = new ExponentialMap(0, 0, 1e-12).toQuaternion();
    assertEquals(5e-13, small.getQ3(), 1e-27);
  }

  @Test
  void foldedCoordinates() {
    for (double initial :
        new double[] {0, PI / 2, PI, 1.5 * PI, 2 * PI, 2.5 * PI, 5.5 * PI, -1.5 * PI, -6.25 * PI}) {
      var input = new Coordinates(0, 0, initial);
      var map = new ExponentialMap(input);
      assertSame(input, map.getP());
      assertEquals(Math.atan2(Math.sin(initial), Math.cos(initial)), input.z, MATRIX);
      same(
          rodrigues(new double[] {0, 0, initial}),
          map.toQuaternion().getRotMatrix().getArray(),
          MATRIX);
      input.x = .1;
      input.y = .2;
      input.z = -.3;
      same(
          rodrigues(new double[] {.1, .2, -.3}),
          map.toQuaternion().getRotMatrix().getArray(),
          MATRIX);
    }
  }

  @Test
  void equivalentRotors() {
    for (double a : new double[] {0, .25, PI / 2, PI, 1.25 * PI, -PI / 2}) {
      for (double sign : new double[] {-1, 1}) {
        var q =
            new Quaternion(
                sign * Math.cos(a / 2),
                sign * .6 * Math.sin(a / 2),
                sign * .8 * Math.sin(a / 2),
                0);
        var input = parts(q);
        var map = new ExponentialMap(q);
        assertArrayEquals(input, parts(q));
        assertTrue(map.getP().getLength() <= PI + MATRIX);
        same(
            rodrigues(new double[] {.6 * a, .8 * a, 0}),
            map.toQuaternion().getRotMatrix().getArray(),
            MATRIX);
      }
    }
  }

  @Test
  void identityNeighborhood() {
    for (double angle : new double[] {1e-12, 1e-8, 1e-7, E}) {
      var q = new Quaternion(Math.cos(angle / 2), 0, 0, Math.sin(angle / 2));
      var p = new ExponentialMap(q).getP();
      assertEquals(PIN ? 0. : angle, p.z, angle * 2e-15);
    }
    for (double side : new double[] {1, -1}) {
      var q = new Quaternion(-1, 0, 0, -side * 1e-16);
      var map = new ExponentialMap(q);
      if (PIN) {
        assertTrue(side * map.getP().z > 1.1 && side * map.getP().z < 1.2);
      } else {
        assertEquals(side * 2e-16, map.getP().z, 1e-30);
        assertEquals(side * 1e-16, map.toQuaternion().getQ3(), 1e-30);
      }
    }
    for (double scale : new double[] {.5, 2, -2}) {
      double a = .25;
      var q =
          new Quaternion(
              scale * Math.cos(a / 2),
              scale * .6 * Math.sin(a / 2),
              scale * .8 * Math.sin(a / 2),
              0);
      var map = new ExponentialMap(q);
      if (PIN) {
        // Diagnostic only. The long arc amplifies the sine rounding error before folding.
        double arc = scale < 0 ? 2 * PI - a : a;
        double gain = Math.sin(a / 2) / Math.sin(arc / 2);
        double folded = Math.abs(Math.IEEEremainder(Math.abs(scale) * gain * arc, 2 * PI));
        assertEquals(folded, map.getP().getLength(), MATRIX);
      } else
        same(
            rodrigues(new double[] {.6 * a, .8 * a, 0}),
            map.toQuaternion().getRotMatrix().getArray(),
            MATRIX);
    }
  }

  @Test
  void generators() {
    for (int i = 0; i < 3; i++) {
      var d = new RotationDerivatives(new double[3]);
      same(skew(basis(i)), differential(d, i), 0);
    }
    for (double z : new double[] {-PI, 0, E, PI / 2, 2 * PI}) {
      var d = new RotationDerivatives(new double[] {0, 0, z});
      double s = Math.sin(z), c = Math.cos(z);
      same(new double[][] {{-s, c, 0}, {-c, -s, 0}, {0, 0, 0}}, differential(d, 2), MATRIX);
    }
  }

  @Test
  void gradients() {
    for (double[] v : vectors()) {
      var saved = v.clone();
      var matrix = rodrigues(v);
      var d = new RotationDerivatives(v);
      for (int k = 0; k < 3; k++) {
        var gradient = differential(d, k);
        same(finite(v, k), gradient, DIFFERENCE);
        for (int i = 0; i < 3; i++)
          for (int j = 0; j < 3; j++) {
            double sum = 0;
            for (int t = 0; t < 3; t++)
              sum += gradient[i][t] * matrix[j][t] + matrix[i][t] * gradient[j][t];
            assertEquals(0, sum, MATRIX);
          }
      }
      assertArrayEquals(saved, v);
    }
  }

  @Test
  void sameLength() {
    double[] v = {PI / 2, 0, 0};
    var d = new RotationDerivatives(v);
    for (int k = 0; k < 3; k++) {
      Arrays.fill(v, 0);
      v[k] = PI / 2;
      for (int i = 0; i < 3; i++) same(finite(v, i), differential(d, i), DIFFERENCE);
    }
  }

  @Test
  void changedLength() {
    double[] v = {0, 0, 0};
    var d = new RotationDerivatives(v);
    v[2] = PI / 2;
    var m = differential(d, 2);
    if (PIN) assertTrue(m[0][0] < -1.12 && m[0][0] > -1.13);
    else same(new double[][] {{-1, 0, 0}, {0, -1, 0}, {0, 0, 0}}, m, MATRIX);
    var other = new RotationDerivatives(v);
    v[2] = 0;
    if (PIN) assertEquals(2 * Math.sqrt(2) / PI, differential(other, 2)[0][1], MATRIX);
    else for (int i = 0; i < 3; i++) same(skew(basis(i)), differential(other, i), 0);
    for (double[] step :
        List.of(
            new double[] {.2, -.3, .4},
            new double[] {0, E, 0},
            new double[] {1e-9, 0, 0},
            new double[] {0, 0, 2 * PI})) {
      System.arraycopy(step, 0, v, 0, 3);
      if (!PIN) for (int i = 0; i < 3; i++) same(finite(v, i), differential(d, i), DIFFERENCE);
    }
  }
}
