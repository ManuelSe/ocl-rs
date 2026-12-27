import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.StereoMolecule;
import org.junit.jupiter.api.Test;

class HydrogenWedgeGeometryTest {
  private static final int[] Z = {35, 17, 9, 1};

  // IUPAC ST-1.1.2. Require every successive pair of plain bonds to span less than 180°.
  private static boolean preferred(int[] direction, int wedge) {
    int first = wedge == 0 ? 1 : 0, previous = direction[first];
    for (int i = first + 1; i < 4; i++)
      if (i != wedge) {
        if (direction[i] - previous >= 12) return false;
        previous = direction[i];
      }
    return 24 + direction[first] - previous < 12;
  }

  private static int volumeHand(double[][] site) {
    // Priority order Br > Cl > F > H. Translate the lowest priority ligand to the origin.
    double[][] v = new double[3][3];
    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) v[i][j] = site[i][j] - site[3][j];
    double det = 0;
    for (int i = 0; i < 3; i++) {
      int j = (i + 1) % 3, k = (i + 2) % 3;
      det += v[0][i] * (v[1][j] * v[2][k] - v[1][k] * v[2][j]);
    }
    assertTrue(Math.abs(det) > 1e-6);
    return det < 0 ? cAtomCIPParityRorM : cAtomCIPParitySorP;
  }

  private static void verify(int[] direction, int wedge, int height, int reflection)
      throws Exception {
    var m = new StereoMolecule();
    int center = m.addAtom(6);
    double[][] site = new double[4][3];
    for (int i = 0; i < 4; i++) {
      double theta = direction[i] * Math.PI / 12;
      site[i][0] = StrictMath.cos(theta);
      site[i][1] = reflection * StrictMath.sin(theta);
      site[i][2] = i == wedge ? height : 0;
      int atom = m.addAtom(site[i][0], -site[i][1]);
      m.setAtomicNo(atom, Z[i]);
      m.setAtomMapNo(atom, 100 + i, false);
      int type = i != wedge ? cBondTypeSingle : height > 0 ? cBondTypeUp : cBondTypeDown;
      m.addBond(center, atom, type);
    }
    int expected = volumeHand(site);
    m.validate();
    assertEquals(expected, m.getAtomCIPParity(center));
    String id = m.getIDCode();
    m.removeExplicitHydrogens(true);
    m.validate();
    assertEquals(4, m.getAllAtoms());
    assertEquals(1, m.getImplicitHydrogens(center));
    assertEquals(expected, m.getAtomCIPParity(center));
    assertEquals(id, m.getIDCode());
    for (int i = 0; i < 3; i++) {
      assertEquals(100 + i, m.getAtomMapNo(i + 1));
      assertEquals(site[i][0], m.getAtomX(i + 1));
      assertEquals(-site[i][1], m.getAtomY(i + 1));
    }
  }

  @Test
  void preferredLayouts() throws Exception {
    int cases = 0;
    for (int wedge = 0; wedge < 4; wedge++)
      for (int a = 2; a <= 18; a++)
        for (int b = a + 2; b <= 20; b++)
          for (int c = b + 2; c <= 22; c++) {
            int[] direction = {0, a, b, c};
            if (!preferred(direction, wedge)) continue;
            for (int height : new int[] {-1, 1})
              for (int reflection : new int[] {-1, 1}) {
                verify(direction, wedge, height, reflection);
                cases++;
              }
          }
    assertEquals(4416, cases);
  }
}
