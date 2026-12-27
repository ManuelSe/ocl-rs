import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.conf.torsionstrain.*;
import com.actelion.research.chem.potentialenergy.TorsionConstraint;
import org.junit.jupiter.api.Test;

class TorsionSeamTest {
  private static StereoMolecule mol(String s) {
    var m = new SmilesParser().parseMolecule(s);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  @Test
  void flatWindowCrossesZero() {
    var c = new Conformer(mol("CCCC"));
    c.getCoordinates(0).set(0, 1, 0);
    c.getCoordinates(1).set(0, 0, 0);
    c.getCoordinates(2).set(1, 0, 0);
    var t = new TorsionConstraint(c, new int[] {0, 1, 2, 3}, 0, 10);
    for (double phi : new double[] {-1e-7, -0.0, 0.0, 1e-7}) {
      c.getCoordinates(3).set(1, Math.cos(phi), -Math.sin(phi));
      double[] g = new double[12];
      assertEquals(0, t.getFGValue(g));
      assertArrayEquals(new double[12], g);
    }
  }

  @Test
  void fittedEndpoints() {
    for (String s : new String[] {"CCCC", "CC(C)CC", "CC(C)C(C)C"}) {
      var helper = new BondRotationHelper(mol(s));
      var id = helper.getTorsionIDs()[0];
      var f = StatisticalTorsionPotential.getInstance().getFunction(id);
      assertEquals(72, f.getOccurencesArray().length);
      assertEquals(5, StatisticalTorsionPotential.BIN_SIZE);
      double[] start = f.getFGValue(0), end = f.getFGValue(360);
      // Document independent extrapolations from the first and last spline segments.
      assertTrue(Math.abs(start[0] - end[0]) > .1);
      assertTrue(Math.abs(start[1] - end[1]) > .1);
      for (double degree : new double[] {0, 360}) {
        double h = 1e-5;
        double[] point = f.getFGValue(degree);
        double plus = f.getFGValue(degree + h)[0];
        double minus = f.getFGValue(degree - h)[0];
        assertEquals(point[1], (plus - minus) / (2 * h), 1e-8);
      }
    }
  }

  @Test
  void ringExclusion() {
    int count = 0;
    for (String s : new String[] {"CC1CC1C", "C1C2C1C2", "C1C2C3C1C23"}) {
      var m = mol(s);
      assertEquals(0, new BondRotationHelper(m).getRotatableBonds().length);
      for (int b = 0; b < m.getBonds(); b++)
        if (m.getBondRingSize(b) == 3) {
          count++;
          assertNull(TorsionDB.getTorsionID(m, b, new int[4], null));
        }
    }
    assertEquals(13, count);
  }

  @Test
  void sharedVirtualRear() {
    // Synthetic gradient routing fixture. The shared site is not an assigned ring torsion.
    var c = new Conformer(mol("C1C(C)C1C"));
    c.getCoordinates(0).set(0, -.5, .5);
    c.getCoordinates(1).set(0, 0, 0);
    c.getCoordinates(2).set(0, -.5, -.5);
    c.getCoordinates(3).set(1, 0, 0);
    c.getCoordinates(4).set(1, .5, .5);
    var coords =
        new Coordinates[] {
          new Coordinates(0, 1, 0),
          c.getCoordinates(1),
          c.getCoordinates(3),
          new Coordinates(1, 0, -1)
        };
    for (int i : new int[] {0, 1}) {
      int[][] rear = i == 0 ? new int[][] {{0, 2}, {0, 4}} : new int[][] {{2, 0}, {4, 0}};
      double[] g = new double[15];
      StatisticalTorsionTerm.getCartesianTorsionGradient(
          new int[] {-1, 1, 3, -1}, c, g, 1, coords, rear);
      // For the +90 degree case, terminal gradients are +z and -y.
      assertArrayEquals(new double[] {0, 1, -1}, new double[] {g[0], g[1], g[2]}, 1e-12);
      for (int j = 0; j < 3; j++) assertEquals(g[j], g[6 + j] + g[12 + j], 1e-12);
    }
  }
}
