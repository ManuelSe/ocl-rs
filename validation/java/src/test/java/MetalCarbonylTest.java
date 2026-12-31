import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule3D;
import com.actelion.research.chem.io.pdb.calc.BondOrderCalculator;
import org.junit.jupiter.api.Test;

class MetalCarbonylTest {
  private static final boolean PIN = true;

  private static int atom(Molecule3D m, int z, double x, double y) {
    int i = m.addAtom(z);
    m.setAtomX(i, x);
    m.setAtomY(i, y);
    m.setAtomZ(i, 0.5);
    return i;
  }

  private static void check(
      double length, int metal, int hydrogens, boolean supplied, int helper, boolean triple)
      throws Exception {
    Molecule3D m = new Molecule3D();
    int c = atom(m, 6, 0, 0), o = atom(m, 8, length, 0);
    if (supplied) m.addBond(c, o, 1);
    if (metal != 0) m.addBond(c, atom(m, metal, -1.9, 0), cBondTypeMetalLigand);
    for (int i = 0; i < hydrogens; i++) {
      int h = atom(m, 1, -0.55, i == 0 ? 0.95 : -0.95);
      if (supplied) m.addBond(c, h, 1);
    }
    if (hydrogens == -1) m.addBond(o, atom(m, 1, length + 0.7, 0.7), 1);
    if (helper != 0) m.ensureHelperArrays(helper);
    new BondOrderCalculator(m).calculateBondOrders();
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(triple ? 3 : 2, m.getBondOrder(m.getBond(c, o)));
    assertEquals(metal == 0 ? 0 : 1, m.getMetalBondedConnAtoms(c));
    if (hydrogens == -1) {
      // The control concerns exclusion from CO recognition only.
      assertEquals(triple ? 4 : 3, m.getOccupiedValence(o));
      return;
    }
    assertEquals(triple ? -1 : 0, m.getAtomCharge(c));
    assertEquals(triple ? 1 : 0, m.getAtomCharge(o));
    assertEquals((triple ? 3 : 2) + hydrogens, m.getOccupiedValence(c));
  }

  @Test
  void explicitHydrogen() throws Exception {
    for (int h :
        new int[] {
          0, cHelperNeighbours, cHelperRingsSimple, cHelperRings, cHelperParities, cHelperCIP
        }) {
      for (boolean supplied : new boolean[] {false, true}) check(1.199, 0, 2, supplied, h, PIN);
      check(1.199, 26, 2, true, h, PIN);
      check(1.199, 26, -1, true, h, PIN);
    }
  }

  @Test
  void controls() throws Exception {
    for (int metal : new int[] {26, 28})
      for (double r : new double[] {1.14, 1.199}) check(r, metal, 0, true, cHelperCIP, true);
    for (boolean supplied : new boolean[] {false, true}) {
      check(1.199, 0, 0, supplied, 0, false);
      for (double r : new double[] {1.2, 1.21}) check(r, 0, 2, supplied, cHelperRings, false);
    }
  }
}
