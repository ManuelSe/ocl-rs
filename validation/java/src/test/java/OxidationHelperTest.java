import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.StereoMolecule;
import org.junit.jupiter.api.Test;

class OxidationHelperTest {
  // oxidation-001. getOxidationState documents only cHelperNeighbours.
  private static final boolean PIN = true;

  private static StereoMolecule methanol(int level) {
    var m = new StereoMolecule();
    m.addBond(m.addAtom(6), m.addAtom(8), cBondTypeSingle);
    m.ensureHelperArrays(level);
    return m;
  }

  private static StereoMolecule pyridine(int level) {
    var m = new StereoMolecule();
    for (int i = 0; i < 6; i++) m.addAtom(i == 0 ? 7 : 6);
    for (int i = 0; i < 6; i++)
      m.addBond(i, (i + 1) % 6, i % 2 == 0 ? cBondTypeDouble : cBondTypeSingle);
    m.ensureHelperArrays(level);
    return m;
  }

  @Test
  void documentedMinimum() {
    var m = methanol(cHelperNeighbours);
    assertEquals(3, m.getImplicitHydrogens(0));
    assertEquals(1, m.getImplicitHydrogens(1));
    for (int atom : new int[] {0, 1}) {
      if (PIN) assertThrows(NullPointerException.class, () -> m.getOxidationState(atom));
      else assertEquals(-2, m.getOxidationState(atom));
    }
    // Simple ring detection omits delocalization. The carbon double bonded
    // to N has a different local value unless the ring helpers are promoted.
    var p = pyridine(cHelperRingsSimple);
    assertEquals(PIN ? 1 : 0, p.getOxidationState(1));
    p.ensureHelperArrays(cHelperRings);
    assertEquals(0, p.getOxidationState(1));
  }

  @Test
  void completeRingHelpers() {
    for (int level : new int[] {cHelperRings, cHelperParities, cHelperCIP, cHelperAll}) {
      var m = methanol(level);
      assertEquals(-2, m.getOxidationState(0));
      assertEquals(-2, m.getOxidationState(1));
      m.setBondType(0, cBondTypeDouble);
      m.ensureHelperArrays(level);
      assertEquals(0, m.getOxidationState(0));
      assertEquals(-2, m.getOxidationState(1));
      var p = pyridine(level);
      // OCL gives both ortho carbons the same integer. The six
      // assignments plus five H then sum to -1 for neutral pyridine.
      int[] local = {-3, 0, -1, -1, -1, 0};
      for (int i = 0; i < 6; i++) assertEquals(local[i], p.getOxidationState(i));
    }
  }
}
