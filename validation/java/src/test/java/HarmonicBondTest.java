import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.potentialenergy.BondConstraint;
import org.junit.jupiter.api.Test;

class HarmonicBondTest {
  @Test
  void distanceAndSlope() {
    var m = new SmilesParser().parseMolecule("CCO");
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var c = new Conformer(m);
    c.getCoordinates(1).set(2, 3, 4);
    for (int[] pair : new int[][] {{1, 2}, {2, 1}}) {
      var f = new BondConstraint(c, pair, 1.5);
      for (double distance : new double[] {1.25, 1.5, 1.75}) {
        double x = 2 + .6 * distance, y = 3 + .8 * distance;
        c.getCoordinates(2).set(x, y, 4);
        double[] g = {1, 2, 3, 4, 5, 6, 7, 8, 9};
        double slope = 50 * (distance - 1.5);
        assertEquals(25 * Math.pow(distance - 1.5, 2), f.getFGValue(g), 2e-14);
        assertArrayEquals(
            new double[] {
              1, 2, 3, 4 - .6 * slope, 5 - .8 * slope, 6, 7 + .6 * slope, 8 + .8 * slope, 9
            },
            g,
            5e-14);
        double h = 1e-5;
        c.getCoordinates(2).set(x + h, y, 4);
        double plus = f.getFGValue(new double[9]);
        c.getCoordinates(2).set(x - h, y, 4);
        double minus = f.getFGValue(new double[9]);
        assertEquals(.6 * slope, (plus - minus) / (2 * h), 2e-9);
      }
    }
  }

  @Test
  void coincidentConvention() {
    var m = new SmilesParser().parseMolecule("CC");
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var c = new Conformer(m);
    c.getCoordinates(0).set(1, 2, 3);
    c.getCoordinates(1).set(1, 2, 3);
    var f = new BondConstraint(c, new int[] {0, 1}, 1.5);
    double[] g = new double[6];
    assertEquals(56.25, f.getFGValue(g));
    assertArrayEquals(new double[6], g);
    c.getCoordinates(0).x += .01;
    assertTrue(f.getFGValue(g) < 56.25);
  }
}
