import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule3D;
import com.actelion.research.chem.io.pdb.calc.BondOrderCalculator;
import org.junit.jupiter.api.Test;

class HaloalkyneTest {
  private static final boolean PIN = true;

  static int order(int z, double r, double cc, double angle, int flags, int helper)
      throws Exception {
    Molecule3D m = new Molecule3D();
    int[] map = new int[4];
    for (int k = 0; k < 4; k++) {
      int i = (flags & 1) == 0 ? k : 3 - k;
      int a = m.addAtom(i == 3 ? z : 6);
      map[i] = a;
      double x =
          switch (i) {
            case 0 -> -1.47;
            case 1 -> 0;
            case 2 -> cc;
            default -> cc - r * Math.cos(Math.toRadians(angle));
          };
      m.setAtomX(a, x);
      m.setAtomY(a, i == 3 ? r * Math.sin(Math.toRadians(angle)) : 0);
      m.setAtomZ(a, 0.75);
    }
    if ((flags & 2) == 0) for (int i = 1; i < 4; i++) m.addBond(map[i - 1], map[i], 1);
    if (helper != 0) m.ensureHelperArrays(helper);
    new BondOrderCalculator(m).calculateBondOrders();
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(3, m.getBonds());
    assertEquals(1, m.getBondOrder(m.getBond(map[0], map[1])));
    assertEquals(1, m.getBondOrder(m.getBond(map[2], map[3])));
    for (int i = 0; i < 4; i++) assertEquals(0, m.getAtomCharge(i));
    return m.getBondOrder(m.getBond(map[1], map[2]));
  }

  @Test
  void terminalHalogen() throws Exception {
    int[] elements = {9, 17, 35, 53};
    double[] lengths = {1.28, 1.64, 1.89, 2.0};
    for (int i = 0; i < 4; i++)
      for (int flags = 0; flags < 4; flags++)
        for (int h :
            new int[] {
              0, cHelperNeighbours, cHelperRingsSimple, cHelperRings, cHelperParities, cHelperCIP
            }) assertEquals(PIN ? 2 : 3, order(elements[i], lengths[i], 1.20, 180, flags, h));
  }

  @Test
  void controls() throws Exception {
    for (int flags = 0; flags < 4; flags++) {
      assertEquals(3, order(6, 1.46, 1.2, 180, flags, 0));
      assertEquals(2, order(35, 1.89, 1.34, 120, flags, 0));
      assertEquals(1, order(35, 1.89, 1.54, 110, flags, 0));
    }
  }
}
