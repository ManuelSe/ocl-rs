import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class UnbondedLengthTest {
  @Test
  void inferredScale() {
    for (double scale : new double[] {0.5, 1, 2, 4}) {
      var m = new StereoMolecule();
      m.addAtom(0, 0, 0);
      m.addAtom(0, 0, 0);
      m.addAtom(3 * scale, 4 * scale, 0);
      m.addAtom(0, 0, 12 * scale);
      assertEquals(3 * scale, m.getAverageBondLength());
      assertEquals(3 * scale, m.getAverageBondLength(7.0));
      assertEquals(3 * scale, m.getAverageBondLength(4, 0));
      assertEquals(3 * scale, m.getAverageBondLength(4, 0, 7));
      assertEquals(3 * scale, m.getAverageBondLength(true));
      assertEquals(3 * scale, m.getAverageBondLength(false));
      assertEquals(7, m.getAverageBondLength(2, 0, 7));
    }
  }

  @Test
  void realBonds() {
    var m = new StereoMolecule();
    m.addAtom(0, 0, 0);
    m.addAtom(3, 4, 0);
    m.addAtom(3, 4, 12);
    m.addBond(0, 1, Molecule.cBondTypeSingle);
    assertEquals(5, m.getAverageBondLength());
    m.addBond(1, 2, Molecule.cBondTypeSingle);
    assertEquals(8.5, m.getAverageBondLength());
    assertEquals(5, m.getAverageBondLength(2, 1));
  }
}
