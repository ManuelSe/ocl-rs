import static java.lang.Math.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.phesa.pharmacophore.PharmacophoreCalculator;
import com.actelion.research.chem.phesa.pharmacophore.pp.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class AcceptorSumGradientTest {
  // phesamath-006
  private static final boolean PIN = true;
  private static final int[] NEIGHBORS = {0, 2, 3};

  private static StereoMolecule molecule(int n) throws Exception {
    var parser = new SmilesParser();
    parser.setRandomSeed(5);
    var m = parser.parseMolecule(n == 2 ? "COC" : "CN(C)C");
    m.ensureHelperArrays(Molecule.cHelperCIP);
    // Use a non-planar starting pose for the tertiary nitrogen.
    for (int i = 0; i <= n; i++)
      m.getAtomCoordinates(i).set(i == 0 ? -1 : 0, i == 2 ? -2 : 0, i == 3 ? -3 : 0);
    return m;
  }

  private static AcceptorPoint point(int n) throws Exception {
    var m = molecule(n);
    var points = PharmacophoreCalculator.getPharmacophorePoints(m);
    assertEquals(1, points.size());
    var a = assertInstanceOf(AcceptorPoint.class, points.get(0));
    assertEquals(1, a.getCenterID());
    assertEquals(0, a.getAcceptorID());
    assertEquals(n, m.getAllConnAtoms(1));
    return a;
  }

  private static void refresh(AcceptorPoint a, double[] v) {
    var xyz = new Coordinates[v.length / 3];
    for (int i = 0; i < xyz.length; i++)
      xyz[i] = new Coordinates(v[3 * i], v[3 * i + 1], v[3 * i + 2]);
    a.updateCoordinates(xyz);
  }

  private static double score(AcceptorPoint a, double[] v, Coordinates d, double s) {
    refresh(a, v);
    var g = new PPGaussian(6, a);
    return s * g.getSimilarity(g, d);
  }

  private static double difference(
      AcceptorPoint a, double[] v, Coordinates d, double s, int i, double h) {
    double[] up = v.clone(), down = v.clone();
    up[i] += h;
    down[i] -= h;
    return (score(a, up, d, s) - score(a, down, d, s)) / (2 * h);
  }

  private static double[] original(int n, int size, Coordinates d, double s) {
    double[] expected = new double[size];
    for (int i = 0; i <= n; i++) {
      double f = (i == 1 ? n : -1) * s / 3;
      expected[3 * i] = d.x * f;
      expected[3 * i + 1] = d.y * f;
      expected[3 * i + 2] = d.z * f;
    }
    return expected;
  }

  @Test
  void orthogonalArms() throws Exception {
    var d = new Coordinates(1, 0, 0);
    for (int n : new int[] {2, 3}) {
      var a = point(n);
      double[] v = Arrays.copyOf(new double[] {-1, 0, 0, 0, 0, 0, 0, -2, 0, 0, 0, -3}, 3 * n + 3);
      assertEquals(2 + 1 / sqrt(n), score(a, v, d, 3), 1e-14);
      // The x component of a unit bisector is cos(theta/2). At a right angle
      // the slope magnitude is 1/(2 sqrt(2)), divided by the corresponding arm length.
      double b = .5 / sqrt(2), c = 1 / (3 * sqrt(3));
      double[] expected =
          n == 2
              ? new double[] {0, b, 0, b / 2, -b, 0, -b / 2, 0, 0}
              : new double[] {
                0, c, c, 5 * c / 3, -4 * c / 3, -1.5 * c, -c, 0, c / 2, -2 * c / 3, c / 3, 0
              };
      double[] g = new double[v.length];
      a.getDirectionalityDerivativeCartesian(g, v, d, 3);
      for (int i = 0; i < v.length; i++)
        assertEquals(expected[i], difference(a, v, d, 3, i, 1e-5), 2e-10);
      assertArrayEquals(PIN ? original(n, v.length, d, 3) : expected, g, 2e-14);
    }
  }

  @Test
  void forwardControl() throws Exception {
    for (int n : new int[] {2, 3}) {
      var a = point(n);
      // Independent changes of the three positive lengths cannot tilt this direction.
      for (double l : new double[] {.25, 1, 2, 8}) {
        double[] v = {-l, 0, 0, 0, 0, 0, 0, -2 / l, 0, 0, 0, -3 * l};
        refresh(a, v);
        var u = a.getDirectionality();
        assertEquals(1 / sqrt(n), u.x, 1e-14);
        assertEquals(1 / sqrt(n), u.y, 1e-14);
        assertEquals(n == 2 ? 0 : 1 / sqrt(n), u.z, 1e-14);
      }
    }
  }

  @Test
  void spatialScores() throws Exception {
    var rng = new Random(225);
    for (int n : new int[] {2, 3}) {
      var a = point(n);
      for (int trial = 0; trial < 96; trial++) {
        double theta = rng.nextDouble() * 2 * PI,
            z = rng.nextDouble() * 1.8 - .9,
            r = sqrt(1 - z * z);
        var u = new Coordinates(r * cos(theta), r * sin(theta), z);
        var t = new Coordinates(-sin(theta), cos(theta), 0);
        var w = new Coordinates(-z * cos(theta), -z * sin(theta), r);
        var d = u.scaleC(.6).add(t.scaleC(.8));
        Coordinates[] arms = {
          u,
          t.subC(u.scaleC(.1 + .3 * rng.nextDouble())),
          w.subC(u.scaleC(.1 + .3 * rng.nextDouble())).sub(t.scaleC(.1 + .3 * rng.nextDouble()))
        };
        double[] v = new double[3 * (n + 2)];
        for (int k = 0; k < 3; k++) v[3 + k] = 6 * rng.nextDouble() - 3;
        for (int j = 0; j < n; j++) {
          int b = 3 * NEIGHBORS[j];
          var delta = arms[j].scaleC(.7 + 1.1 * rng.nextDouble());
          v[b] = v[3] - delta.x;
          v[b + 1] = v[4] - delta.y;
          v[b + 2] = v[5] - delta.z;
        }
        // Keep the dot product positive even after the small Cartesian displacements.
        double s = trial % 2 == 0 ? .75 : 1;
        assertTrue(score(a, v, d, s) / s > .79);
        double[] g = new double[v.length], before = v.clone();
        a.getDirectionalityDerivativeCartesian(g, v, d, s);
        assertArrayEquals(before, v);
        if (PIN) assertArrayEquals(original(n, v.length, d, s), g, 1e-14);
        double error = 0;
        for (double h : new double[] {1e-5, 5e-6})
          for (int i = 0; i < v.length; i++) {
            double slope = difference(a, v, d, s, i, h);
            error = max(error, abs(g[i] - slope));
            assertEquals(slope, difference(a, v, d, s, i, h / 2), 2e-9);
          }
        if (PIN) assertTrue(error > 1e-3);
        else assertTrue(error < 2e-9);
        for (int k = 0; k < 3; k++) {
          double sum = 0;
          for (int i = k; i < g.length; i += 3) sum += g[i];
          assertEquals(0, sum, 2e-14);
        }
        double[] added = v.clone();
        a.getDirectionalityDerivativeCartesian(added, v, d, s);
        for (int i = 0; i < g.length; i++) assertEquals(g[i] + v[i], added[i], 2e-14);
        double[] scaled = v.clone(), other = new double[v.length];
        for (int i = 0; i < v.length; i++) scaled[i] = v[i] * 2 + 3 - i % 3;
        a.getDirectionalityDerivativeCartesian(other, scaled, d, s);
        for (int i = 0; i < g.length; i++) assertEquals(PIN ? g[i] : g[i] / 2, other[i], 2e-14);
      }
    }
  }

  @Test
  void zeroLengthsAndCancellation() throws Exception {
    var d = new Coordinates(1, 2, 3);
    for (int n : new int[] {2, 3}) {
      var a = point(n);
      // Three equal-length vectors sum to exactly zero, including after normalization.
      double[] balanced =
          n == 2
              ? new double[] {-1, 0, 0, 0, 0, 0, 2, 0, 0}
              : new double[] {-1, -1, 0, 0, 0, 0, 1, 0, -1, 0, 1, 1};
      for (int j = -1; j < n; j++) {
        double[] v = balanced.clone();
        if (j >= 0) Arrays.fill(v, 3 * NEIGHBORS[j], 3 * NEIGHBORS[j] + 3, 0);
        double[] dest = balanced.clone(), raw = original(n, v.length, d, 3);
        a.getDirectionalityDerivativeCartesian(dest, v, d, 3);
        for (int i = 0; i < dest.length; i++)
          assertEquals(balanced[i] + (PIN ? raw[i] : 0), dest[i], 1e-14);
      }
    }
  }

  @Test
  void almostOpposite() throws Exception {
    var a = point(2);
    var d = new Coordinates(0, .6, .8);
    for (int exponent : new int[] {8, 16, 24, 34}) {
      double e = scalb(1., -exponent), l = hypot(1, e);
      // Avoid subtracting nearly equal lengths when computing the resultant.
      double size = e / l * hypot(1, e / (1 + l));
      double[] v = {-1, 0, 0, 0, 0, 0, 1, -e, 0}, g = new double[9];
      a.getDirectionalityDerivativeCartesian(g, v, d, .75);
      // The z direction is normal to both arms and their sum.
      assertEquals(-.2, difference(a, v, d, .75, 2, 1e-5 * size) * size, 2e-10);
      assertEquals(PIN ? -.2 * size : -.2, g[2] * size, 2e-14);
    }
  }
}
