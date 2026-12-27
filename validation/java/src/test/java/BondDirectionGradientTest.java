import static java.lang.Math.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.phesa.pharmacophore.pp.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class BondDirectionGradientTest {
  // phesamath-004
  private static final boolean PIN = true;
  private static final double[] X = {0, 0, 0, 1, 0, 0, 4, 5, 6};

  private static List<IPharmacophorePoint> points() {
    var m = new StereoMolecule();
    m.addAtom(8);
    m.addAtom(1);
    m.addBond(0, 1, 1);
    m.setAtomX(1, 1);
    var exit = new StereoMolecule();
    exit.addAtom(6);
    exit.addAtom(0);
    exit.setAtomCustomLabel(1, "17");
    exit.addBond(0, 1, 1);
    exit.setAtomX(1, 1);
    return List.of(new DonorPoint(m, 0, 1, 7), new ExitVectorPoint(exit, 0, 1));
  }

  private static Coordinates[] xyz(double[] v) {
    Coordinates[] x = new Coordinates[v.length / 3];
    for (int i = 0; i < x.length; i++) x[i] = new Coordinates(v[3 * i], v[3 * i + 1], v[3 * i + 2]);
    return x;
  }

  private static void checkPoint(Coordinates p, double x, double y, double z) {
    assertArrayEquals(new double[] {x, y, z}, new double[] {p.x, p.y, p.z}, 2e-14);
  }

  private static double score(IPharmacophorePoint p, double[] v, Coordinates d, double sim) {
    p.updateCoordinates(xyz(v));
    var g = new PPGaussian(6, p);
    return sim * g.getSimilarity(g, d);
  }

  private static double slope(
      IPharmacophorePoint p, double[] v, Coordinates d, double sim, int i, double h) {
    double before = v[i];
    v[i] = before + h;
    double high = score(p, v, d, sim);
    v[i] = before - h;
    double low = score(p, v, d, sim);
    v[i] = before;
    return (high - low) / (2 * h);
  }

  @Test
  void unitDirection() {
    var d = new Coordinates(.6, .8, 0);
    for (var p : points()) {
      double[] v = X.clone();
      assertEquals(.65, score(p, v, d, .75), 1e-15);
      checkPoint(p.getDirectionality(), 1, 0, 0);
      // An axial displacement keeps +x fixed. A unit transverse displacement
      // changes the angle by one radian to first order at unit length.
      double[] exact = {0, -.2, 0, 0, .2, 0, 0, 0, 0};
      double[] observed = {-.15, -.2, 0, .15, .2, 0, 0, 0, 0};
      double[] g = new double[9];
      p.getDirectionalityDerivativeCartesian(g, v, d, .75);
      assertArrayEquals(PIN ? observed : exact, g, 1e-14);
      for (int i = 0; i < 9; i++) assertEquals(exact[i], slope(p, v, d, .75, i, 1e-5), 1e-10);
      assertArrayEquals(X, v);
    }
  }

  @Test
  void cartesianScores() {
    var rng = new Random(222);
    for (int n = 0; n < 96; n++) {
      double theta = 2 * PI * rng.nextDouble(), z = 1.8 * rng.nextDouble() - .9;
      double r = sqrt(1 - z * z), ux = r * cos(theta), uy = r * sin(theta);
      // d = 0.6 u + 0.8 t, with a known perpendicular unit tangent t.
      var d = new Coordinates(.6 * ux - .8 * sin(theta), .6 * uy + .8 * cos(theta), .6 * z);
      double length = .6 + 1.9 * rng.nextDouble();
      double x0 = 6 * rng.nextDouble() - 3,
          y0 = 6 * rng.nextDouble() - 3,
          z0 = 6 * rng.nextDouble() - 3;
      double[] v = {x0, y0, z0, x0 + length * ux, y0 + length * uy, z0 + length * z, 5, 4, -2};
      double[] original = v.clone();
      double sim = n % 2 == 0 ? .75 : 1;
      for (var p : points()) {
        assertEquals(sim * 2.6 / 3, score(p, v, d, sim), 2e-14);
        checkPoint(p.getDirectionality(), ux, uy, z);
        double[] g = new double[9];
        p.getDirectionalityDerivativeCartesian(g, v, d, sim);
        double scale = sim / 3;
        double gx = PIN ? scale * d.x : -scale * .8 * sin(theta) / length;
        double gy = PIN ? scale * d.y : scale * .8 * cos(theta) / length;
        double gz = PIN ? scale * d.z : 0;
        assertArrayEquals(new double[] {-gx, -gy, -gz, gx, gy, gz, 0, 0, 0}, g, 1e-14);
        double dx = -scale * .8 * sin(theta) / length, dy = scale * .8 * cos(theta) / length;
        double[] closed = {-dx, -dy, 0, dx, dy, 0, 0, 0, 0};
        for (double h : new double[] {1e-5, 5e-6})
          for (int i = 0; i < 9; i++) {
            double numeric = slope(p, v, d, sim, i, h);
            assertEquals(closed[i], numeric, 2e-9);
            if (!PIN) assertEquals(g[i], numeric, 2e-9);
          }
        // Projection onto the bond must vanish for a normalized direction.
        assertEquals(PIN ? .6 * scale : 0, ux * g[3] + uy * g[4] + z * g[5], 2e-14);
        assertArrayEquals(original, v);
        checkPoint(d, .6 * ux - .8 * sin(theta), .6 * uy + .8 * cos(theta), .6 * z);
      }
    }
  }

  @Test
  void remappedCoordinates() {
    for (var p : points()) {
      p.updateAtomIndices(new int[] {2, 0, 1});
      assertArrayEquals(new int[] {2, 0}, p.getAtomIndices());
      // The stored direction is still +x. The supplied Cartesian state points along +y.
      for (double length : new double[] {.5, 1, 2, 8}) {
        double[] v = {2, 3 + length, 4, 6, 7, 8, 2, 3, 4};
        double[] g = {1, 2, 3, 4, 5, 6, 7, 8, 9};
        p.getDirectionalityDerivativeCartesian(g, v, new Coordinates(0, .6, .8), .75);
        double y = PIN ? .15 : 0, z = PIN ? .2 : .2 / length;
        assertArrayEquals(new double[] {0, y, z, 4, 5, 6, 0, -y, -z}, g, 1e-14);
        checkPoint(p.getDirectionality(), 1, 0, 0);
      }
      p.setCenterID(1);
      assertEquals(1, p.getCenterID());
      assertArrayEquals(
          p instanceof ExitVectorPoint ? new int[] {1, 0} : new int[] {2, 1}, p.getAtomIndices());
      p.updateCoordinates(xyz(X));
      checkPoint(p.getCenter(), 1, 0, 0);
    }
  }

  @Test
  void undefinedAndAligned() {
    for (var p : points()) {
      double[] g = X.clone();
      p.getDirectionalityDerivativeCartesian(g, new double[9], new Coordinates(1, 0, 0), .75);
      assertArrayEquals(PIN ? new double[] {-.25, 0, 0, .25, 0, 0, 4, 5, 6} : X, g, 1e-14);
      p.getDirectionalityDerivativeCartesian(g, X, new Coordinates(1, 0, 0), .75);
      double a = PIN ? .25 : 0;
      assertArrayEquals(new double[] {-a, 0, 0, a, 0, 0, 4, 5, 6}, g, 1e-14);
      p.getDirectionalityDerivativeCartesian(g, X, new Coordinates(1, 0, 0), 0);
      assertArrayEquals(new double[] {0, 0, 0, 0, 0, 0, 4, 5, 6}, g, 1e-14);
    }
  }

  @Test
  void nondirectionalControls() {
    var m = new StereoMolecule();
    for (int i = 0; i < 3; i++) m.addAtom(6);
    for (int i = 0; i < 3; i++) m.getAtomCoordinates(i).set(xyz(X)[i]);
    var aliphatic = new AliphaticPoint(m, 0, new ArrayList<>(List.of(0, 1, 2)));
    var ring = new AromRingPoint(m, 0, new ArrayList<>(List.of(0, 1, 2)));
    var simple =
        new SimplePharmacophorePoint(0, new Coordinates(), IPharmacophorePoint.Functionality.DONOR);
    var charge = new ChargePoint(m, 0, new ArrayList<>(List.of(2)), 1);
    for (IPharmacophorePoint p : List.of(aliphatic, ring, simple, charge)) {
      var d = new Coordinates(-1, 0, 0);
      double[] g = X.clone();
      p.setDirectionality(d);
      checkPoint(p.getDirectionality(), 1, 0, 0);
      assertEquals(1, p.getVectorSimilarity(p, d));
      assertEquals(1, p.getVectorSimilarity(p));
      p.getDirectionalityDerivativeCartesian(g, X, d, .75);
      assertArrayEquals(X, g);
      var copy = p.copyPharmacophorePoint();
      copy.setCenterID(1);
      assertEquals(0, p.getCenterID());
      copy.updateAtomIndices(new int[] {2, 0, 1});
      assertEquals(0, copy.getCenterID());
      copy.updateCoordinates(xyz(X));
      if (p == simple || p == charge) {
        assertArrayEquals(new int[] {0}, copy.getAtomIndices());
        checkPoint(copy.getCenter(), p == simple ? 0 : .5, 0, 0);
      } else {
        assertArrayEquals(new int[] {2, 0, 1}, copy.getAtomIndices());
        checkPoint(copy.getCenter(), 5. / 3, 5. / 3, 2);
      }
      if (p == charge) {
        assertEquals(List.of(2), charge.getNeighbours());
        assertEquals(List.of(1), ((ChargePoint) copy).getNeighbours());
      }
    }
  }
}
