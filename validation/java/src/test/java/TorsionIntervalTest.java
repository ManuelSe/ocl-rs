import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.potentialenergy.TorsionConstraint;
import org.junit.jupiter.api.Test;

class TorsionIntervalTest {
  // force-013
  private static final boolean PIN = true;

  private static double energy(double phi, double center, double width) {
    var m = new SmilesParser().parseMolecule("CCCC");
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var c = new Conformer(m);
    c.getCoordinates(0).set(0, 1, 0);
    c.getCoordinates(1).set(0, 0, 0);
    c.getCoordinates(2).set(1, 0, 0);
    double r = Math.toRadians(phi);
    c.getCoordinates(3).set(1, Math.cos(r), -Math.sin(r));
    return new TorsionConstraint(c, new int[] {0, 1, 2, 3}, center, width)
        .getFGValue(new double[12]);
  }

  private static double penalty(double degrees) {
    return 25 * Math.pow(Math.toRadians(degrees), 2);
  }

  @Test
  void wrappedDistances() {
    // Angle, center, half-width, pinned deviation, shortest deviation in degrees.
    double[][] cases = {
      {0, 350, 20, 330, 0}, {5, 350, 20, 325, 0}, {30, 350, 20, 300, 20},
      {350, 30, 10, 310, 30}, {5, 360, 10, 345, 0}, {0, 340, 20, 320, 0},
      {10, 270, 180, 80, 0}, {10, 300, 200, 90, 0}
    };
    for (var row : cases) {
      double expected = penalty(row[4]);
      double observed = energy(row[0], row[1], row[2]);
      if (PIN) {
        assertEquals(penalty(row[3]), observed, 2e-12);
        assertNotEquals(expected, observed, 1);
      } else assertEquals(expected, observed, 2e-12);
    }
  }

  @Test
  void ordinaryAndReflected() {
    for (int offset : new int[] {-75, -20, -10, 0, 10, 20, 75}) {
      double expected = penalty(Math.max(0, Math.abs(offset) - 20));
      for (int center : new int[] {90, 180, 270}) {
        assertEquals(expected, energy(center + offset, center, 20), 2e-12);
      }
    }
    assertEquals(0, energy(355, 5, 15), 2e-12);
    assertEquals(0, energy(5, 0, 10), 2e-12);
    assertEquals(penalty(20), energy(330, 0, 10), 2e-12);
  }
}
