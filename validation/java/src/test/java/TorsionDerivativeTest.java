import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.conf.torsionstrain.StatisticalTorsionTerm;
import com.actelion.research.chem.potentialenergy.TorsionConstraint;
import java.util.Arrays;
import org.junit.jupiter.api.Test;

class TorsionDerivativeTest {
  // force-014
  private static final boolean PIN = true;

  private static Conformer geometry(double angle) {
    var m = new SmilesParser().parseMolecule("CCCC");
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var c = new Conformer(m);
    double r = Math.toRadians(angle);
    c.getCoordinates(0).set(-.4, 1.2, 0);
    c.getCoordinates(1).set(0, 0, 0);
    c.getCoordinates(2).set(1.5, 0, 0);
    c.getCoordinates(3).set(1.9, 1.3 * Math.cos(r), -1.3 * Math.sin(r));
    return c;
  }

  private static void rigid(Conformer c) {
    for (int i = 0; i < 4; i++) {
      var p = c.getCoordinates(i);
      p.set(3 + (p.x - p.y) * Math.sqrt(.5), 4 + (p.x + p.y) * Math.sqrt(.5), 5 + p.z);
    }
  }

  private static double[] difference(Conformer c, TorsionConstraint f, double h) {
    double[] g = new double[12];
    for (int i = 0; i < 12; i++) {
      var p = c.getCoordinates(i / 3);
      double[] xyz = {p.x, p.y, p.z};
      double v = xyz[i % 3];
      xyz[i % 3] = v + h;
      p.set(xyz[0], xyz[1], xyz[2]);
      double plus = f.getFGValue(new double[12]);
      xyz[i % 3] = v - h;
      p.set(xyz[0], xyz[1], xyz[2]);
      double minus = f.getFGValue(new double[12]);
      xyz[i % 3] = v;
      p.set(xyz[0], xyz[1], xyz[2]);
      g[i] = (plus - minus) / (2 * h);
    }
    return g;
  }

  // The helper accepts the two reversed bond vectors as a virtual terminal.
  // For V=2C-A-B the center receives twice dφ/dV and both rear sites receive its negative.
  private static void virtualTerminals() {
    var m = new SmilesParser().parseMolecule("CC(C)C(C)C");
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var c = new Conformer(m);
    c.getCoordinates(0).set(-1, -.5, 1);
    c.getCoordinates(1).set(0, 0, 0);
    c.getCoordinates(2).set(1, -.5, -1);
    c.getCoordinates(3).set(1, 0, 0);
    c.getCoordinates(4).set(.5, 1, .5);
    c.getCoordinates(5).set(.5, -1, .5);
    var coords =
        new Coordinates[] {
          new Coordinates(0, 1, 0),
          c.getCoordinates(1),
          c.getCoordinates(3),
          new Coordinates(1, 0, -1)
        };
    double[] g = new double[18];
    StatisticalTorsionTerm.getCartesianTorsionGradient(
        new int[] {-1, 1, 3, -1}, c, g, 1, coords, new int[][] {{0, 2}, {4, 5}});
    double center = PIN ? -1 : 1;
    assertArrayEquals(
        new double[] {0, 0, -1, 0, 0, center, 0, 0, -1, 0, -center, 0, 0, 1, 0, 0, 1, 0}, g, 1e-12);
  }

  @Test
  void signedDerivatives() {
    virtualTerminals();
    for (double angle : new double[] {45, 90, 179.9999, 180, 180.0001, 230, 270}) {
      var c = geometry(angle);
      for (int pass = 0; pass < 2; pass++) {
        if (pass == 1) rigid(c);
        for (int[] order : new int[][] {{0, 1, 2, 3}, {3, 2, 1, 0}}) {
          var f = new TorsionConstraint(c, order, 140, 10);
          double[] g = new double[12];
          Arrays.fill(g, 3);
          double deviation = Math.toRadians(Math.abs(angle - 140) - 10);
          assertEquals(25 * deviation * deviation, f.getFGValue(g), 2e-12);
          for (int i = 0; i < g.length; i++) g[i] -= 3;
          double[] numeric = difference(c, f, 1e-5);
          assertArrayEquals(numeric, difference(c, f, 5e-6), 3e-8);
          double absSlope = 50 * deviation;
          assertEquals(absSlope / 1.2, Math.abs(numeric[2]), 3e-8);
          if (PIN) {
            for (int i : new int[] {0, 1, 2, 9, 10, 11}) assertEquals(0, g[i]);
            assertNotEquals(numeric[2], g[2], 1);
            if (angle == 270) assertEquals(-numeric[5], g[5], 3e-8);
          } else {
            assertArrayEquals(numeric, g, 3e-8);
            for (int i = 0; i < 3; i++)
              assertEquals(0, g[i] + g[i + 3] + g[i + 6] + g[i + 9], 1e-12);
          }
        }
      }
    }
  }

  @Test
  void inRange() {
    for (double angle : new double[] {100, 110, 120}) {
      var c = geometry(angle);
      var f = new TorsionConstraint(c, new int[] {0, 1, 2, 3}, 110, 15);
      double[] g = new double[12];
      assertEquals(0, f.getFGValue(g));
      assertArrayEquals(new double[12], g);
      assertArrayEquals(g, difference(c, f, 1e-5));
    }
  }
}
