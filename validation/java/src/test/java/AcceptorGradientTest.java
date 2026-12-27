import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.phesa.pharmacophore.pp.AcceptorPoint;
import java.util.*;
import org.junit.jupiter.api.Test;

class AcceptorGradientTest {
  private static final boolean PIN = true;
  private static final double K = Math.sqrt(.5);
  private static final double[] BASE = {0, 1.5, 0, 0, 0, 0, 1.25, 0, 0, 4, 3, 2};

  private static Coordinates p(double x, double y, double z) {
    return new Coordinates(x, y, z);
  }

  private static Coordinates[] points(double[] v) {
    var a = new Coordinates[4];
    for (int i = 0; i < 4; i++) a[i] = p(v[3 * i], v[3 * i + 1], v[3 * i + 2]);
    return a;
  }

  private static AcceptorPoint point(int id, List<Integer> neighbours) {
    var m = new StereoMolecule();
    for (int z : new int[] {6, 6, 8, 6}) m.addAtom(z);
    m.addBond(0, 1, 1);
    m.addBond(1, 2, 2);
    m.addBond(1, 3, 1);
    var a = points(BASE);
    for (int j = 0; j < 4; j++) m.getAtomCoordinates(j).set(a[j]);
    return new AcceptorPoint(m, 2, neighbours, 0, id);
  }

  private static double[] gradient(AcceptorPoint a, double[] v, Coordinates di, double sim) {
    var grad = new double[v.length];
    a.getDirectionalityDerivativeCartesian(grad, v, di, sim);
    return grad;
  }

  private static double score(AcceptorPoint a, double[] v, Coordinates di, double sim) {
    a.updateCoordinates(points(v));
    return a.getDirectionality().dot(di) * sim / 3;
  }

  private static double[] numeric(
      AcceptorPoint a, double[] v, Coordinates di, double sim, double h) {
    double[] result = new double[v.length];
    for (int j = 0; j < v.length; j++) {
      double[] hi = v.clone(), lo = v.clone();
      hi[j] += h;
      lo[j] -= h;
      result[j] = (score(a, hi, di, sim) - score(a, lo, di, sim)) / (2 * h);
    }
    a.updateCoordinates(points(v));
    return result;
  }

  @Test
  void forwardGeometry() {
    for (int sign : new int[] {1, -1}) {
      var a = point(sign == 1 ? 1 : 2, List.of(1, 0));
      var di = p(1, 0, 1);
      assertEquals(K, score(a, BASE, di, 3), 1e-14);
      assertEquals(-sign * K, a.getDirectionality().y, 1e-14);
      double x = K / 1.25, z = sign * K / 1.5;
      double[] analytic = {0, 0, -z, 0, -sign * x, z - x, 0, sign * x, x, 0, 0, 0};
      for (double h : new double[] {1e-5, 5e-6})
        assertArrayEquals(analytic, numeric(a, BASE, di, 3, h), 2e-10);
    }
  }

  @Test
  void otherBranches() {
    // Record the existing non-carbonyl conventions. This does not certify their gradients.
    var di = p(1, 2, -3);
    for (var ids : List.of(List.of(1), List.of(1, 0), List.of(1, 0, 3))) {
      var a = point(0, ids);
      var grad = gradient(a, BASE, di, 3);
      for (int i = 0; i < 4; i++) {
        int n = i == 2 ? ids.size() : (ids.contains(i) ? -1 : 0);
        assertArrayEquals(
            new double[] {n, 2 * n, -3 * n}, Arrays.copyOfRange(grad, 3 * i, 3 * i + 3), 1e-14);
      }
    }
  }

  @Test
  void planarControl() {
    for (int sign : new int[] {1, -1}) {
      var a = point(sign == 1 ? 1 : 2, List.of(1, 0));
      var di = p(1, 0, 1);
      var g = gradient(a, BASE, di, 3);
      double x = K / 1.25, z = sign * K / 1.5;
      if (PIN) {
        assertEquals(-sign * 1.25 * 1.25 * Math.asin(Math.PI / 4), g[1], 1e-14);
        assertArrayEquals(g, gradient(a, BASE, new Coordinates(), 3));
      } else {
        assertArrayEquals(
            new double[] {0, 0, -z, 0, -sign * x, z - x, 0, sign * x, x, 0, 0, 0}, g, 1e-14);
        assertArrayEquals(new double[12], gradient(a, BASE, new Coordinates(), 3), 1e-14);
        for (double[] invalid :
            new double[][] {
              {0, 1, 0, 0, 0, 0, 0, 0, 0, 4, 3, 2},
              {-2, 0, 0, 0, 0, 0, 1, 0, 0, 4, 3, 2}
            }) {
          var prefilled = BASE.clone();
          a.getDirectionalityDerivativeCartesian(prefilled, invalid, di, 3);
          assertArrayEquals(BASE, prefilled);
        }
      }
    }
  }

  @Test
  void cartesianDifferences() {
    var random = new Random(180);
    for (int i = 0; i < 96; i++) {
      var u =
          p(random.nextDouble() - .5, random.nextDouble() - .5, random.nextDouble() - .5).unit();
      var w = p(random.nextDouble() - .5, random.nextDouble() - .5, random.nextDouble() - .5);
      var t = w.subC(u.scaleC(u.dot(w))).unit();
      double l = 1.1 + random.nextDouble() * .4,
          a = 2 * random.nextDouble() - 1,
          b = .7 + random.nextDouble();
      var c =
          p(random.nextDouble() * 8 - 4, random.nextDouble() * 8 - 4, random.nextDouble() * 8 - 4);
      var oxygen = c.addC(u.scaleC(l));
      var neighbour = c.addC(u.scaleC(a)).add(t.scaleC(b));
      double[] v = {
        neighbour.x, neighbour.y, neighbour.z, c.x, c.y, c.z, oxygen.x, oxygen.y, oxygen.z, 4, 3, 2
      };
      var original = v.clone();
      for (int sign : new int[] {1, -1}) {
        var ap = point(sign == 1 ? 1 : 2, List.of(1, 0));
        var di = u.addC(t.scaleC(.25)).add(u.cross(t).scale(.5)).unit();
        double sim = i % 2 == 0 ? .75 : 1;
        var grad = gradient(ap, v, di, sim);
        var forward = u.subC(t.scaleC(sign)).scale(K);
        assertEquals(di.dot(forward) * sim / 3, score(ap, v, di, sim), 1e-13);
        assertTrue(di.dot(forward) > .4);
        var same = gradient(ap, v, di, sim);
        assertArrayEquals(grad, same);
        var reverse = gradient(ap, v, di.scaleC(-1), sim);
        var added = BASE.clone();
        ap.getDirectionalityDerivativeCartesian(added, v, di, sim);
        for (int j = 0; j < v.length; j++) {
          assertEquals(PIN ? grad[j] : -grad[j], reverse[j], 1e-13);
          assertEquals(BASE[j] + grad[j], added[j], 1e-13);
        }
        for (double h : new double[] {1e-5, 5e-6}) {
          var numeric = numeric(ap, v, di, sim, h);
          if (PIN) {
            double worst = 0;
            for (int j = 0; j < 9; j++) worst = Math.max(worst, Math.abs(grad[j] - numeric[j]));
            assertTrue(worst > 1e-4);
          } else assertArrayEquals(numeric, grad, 3e-9);
        }
        if (!PIN) {
          for (int j = 0; j < 3; j++) assertEquals(0, grad[j] + grad[3 + j] + grad[6 + j], 1e-13);
          var dilated = v.clone();
          for (int j = 0; j < 12; j++) dilated[j] = 2 * v[j] + j % 3 - 1;
          var shifted = gradient(ap, dilated, di, sim);
          for (int j = 0; j < 12; j++) assertEquals(grad[j] / 2, shifted[j], 1e-13);
          assertArrayEquals(new double[12], gradient(ap, v, ap.getDirectionality(), sim), 1e-13);
        }
        assertArrayEquals(original, v);
      }
    }
  }
}
