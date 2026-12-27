import static com.actelion.research.chem.Molecule3D.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class Molecule3dHydrogenTest {
  // molecule3d-002
  private static final boolean PIN = true;

  @Test
  void replaceCount() {
    for (int flags = 0; flags < 64; flags++)
      for (int first = 0; first <= 3; first++)
        for (int second = 0; second <= 3; second++) {
          var m = new Molecule3D();
          m.addBond(m.addAtom(6), m.addAtom(6), cBondTypeSingle);
          m.ensureHelperArrays(cHelperNeighbours);
          m.setAtomFlags(0, flags);
          m.setAttachedHydrogenCount(0, first);
          assertEquals(first, m.getAttachedHydrogenCount(0));
          m.setAttachedHydrogenCount(0, second);
          int expected = PIN ? (first | second) : second;
          assertEquals(expected, m.getAttachedHydrogenCount(0));
          assertEquals(1 + expected, m.getOccupiedValence(0));
          assertEquals(1, m.getOccupiedValence(1));
          assertEquals(flags, m.getAtomFlags(0) & ~ATTACHED_HYDROGEN_COUNT);
        }
  }

  @Test
  void bulkFlags() {
    var m = new Molecule3D();
    m.addAtom(6);
    m.addAtom(8);
    m.setAttachedHydrogenCount(0, 3);
    for (int flag : new int[] {RIGID, LIGAND, BACKBONE, FLAG1, IMPORTANT, PREOPTIMIZED}) {
      m.setAllAtomFlag(flag, true);
      assertTrue(m.isAtomFlag(0, flag));
      assertTrue(m.isAtomFlag(1, flag));
      m.setAtomFlag(0, flag, false);
      assertFalse(m.isAtomFlag(0, flag));
      assertTrue(m.isAtomFlag(1, flag));
      m.setAllAtomFlag(flag, false);
      assertEquals(0, m.getAtomFlags(1));
      assertEquals(3, m.getAttachedHydrogenCount(0));
    }
  }
}
