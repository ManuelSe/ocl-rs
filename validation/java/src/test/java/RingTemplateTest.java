import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class RingTemplateTest {
  private static final boolean PIN = true;
  private static final String REVERSE = "C1/C=C\\C/C=C\\CC/C=C\\C/C=C\\CCCCC/C=C\\CC1";
  private static final String FORWARD = "C1/C=C\\CCCCC/C=C\\C/C=C\\CC/C=C\\C/C=C\\CC1";

  private static StereoMolecule read(String text) throws Exception {
    var p = new SmilesParser();
    p.setRandomSeed(42);
    var m = new StereoMolecule();
    p.parse(m, text);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  // Inputs follow one unbranched carbon cycle, in atom order. A simple planar polygon
  // makes exactly one full turn. The templates use unit vectors for successive edges.
  private static void polygon(
      StereoMolecule m, int n, String expected, int turns, double lower, double upper) {
    assertEquals(n, m.getAtoms());
    assertEquals(n, m.getBonds());
    double min = Double.POSITIVE_INFINITY, max = 0, total = 0;
    StringBuilder stereo = new StringBuilder();
    for (int i = 0; i < n; i++) {
      int j = (i + 1) % n, k = (i + 2) % n;
      int bond = m.getBond(i, j);
      assertTrue(bond >= 0);
      assertEquals(n, m.getBondRingSize(bond));
      double x = m.getAtomX(j) - m.getAtomX(i), y = m.getAtomY(j) - m.getAtomY(i);
      double u = m.getAtomX(k) - m.getAtomX(j), v = m.getAtomY(k) - m.getAtomY(j);
      double length = Math.hypot(x, y);
      min = Math.min(min, length);
      max = Math.max(max, length);
      total += Math.atan2(x * v - y * u, x * u + y * v);
      if (m.getBondOrder(bond) == 2) {
        stereo.append(
            switch (m.getBondCIPParity(bond)) {
              case cBondCIPParityEorP -> 'E';
              case cBondCIPParityZorM -> 'Z';
              case cBondCIPParityNone -> '?';
              default -> throw new AssertionError();
            });
      }
    }
    assertEquals(expected, stereo.toString());
    assertEquals(turns, Math.abs(total) / (2 * Math.PI), 1e-9);
    if (PIN && lower > 1) {
      assertTrue(max > lower && max < upper, "longest edge " + max);
    } else if (PIN && turns == 2) {
      assertTrue(min < 0.9);
      assertTrue(max > 1.05);
    } else {
      assertEquals(1, min, 1e-9);
      assertEquals(1, max, 1e-9);
    }
  }

  private static String closure(int n) {
    return "C/1=C\\" + "C".repeat(n - 2) + "1";
  }

  @Test
  void closureStereo() throws Exception {
    polygon(read(closure(15)), 15, PIN ? "Z" : "E", 1, 5.4, 5.5);
    polygon(read(closure(25)), 25, PIN ? "?" : "E", 1, 6.4, 6.5);
  }

  @Test
  void winding() throws Exception {
    polygon(read("C1/C=C/C/C=C\\CCCCCCCCC1"), 15, "EZ", PIN ? 2 : 1, 0, 0);
    polygon(read(closure(21)), 21, "E", PIN ? 2 : 1, 0, 0);
  }

  @Test
  void masks() throws Exception {
    polygon(read("C1/C=C/C/C=C/" + "C".repeat(15) + "1"), 21, "EE", PIN ? 0 : 1, 11.8, 12);
    var m = read(FORWARD);
    polygon(m, 22, "ZZZZZ", 1, 2.6, 2.7);
    assertEquals(read(REVERSE).getIDCode(), m.getIDCode());
  }

  @Test
  void fiveTrans() throws Exception {
    polygon(
        read("C1/C=C/C=C/C=C/C=C/C=C/" + "C".repeat(13) + "1"), 24, "EEEEE", PIN ? 0 : 1, 19.9, 20);
  }

  @Test
  void controls() throws Exception {
    for (int n : new int[] {8, 9, 10, 12, 14, 16, 18, 20, 22, 24, 26, 31}) {
      polygon(read(closure(n)), n, "E", 1, 0, 0);
      polygon(read("C/1=C/" + "C".repeat(n - 2) + "1"), n, "Z", 1, 0, 0);
    }
    polygon(read(REVERSE), 22, "ZZZZZ", 1, 0, 0);
  }
}
