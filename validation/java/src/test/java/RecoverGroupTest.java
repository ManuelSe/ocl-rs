import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class RecoverGroupTest {
  static final boolean PIN = true;
  static final int[] HELPERS = {
    0,
    cHelperNeighbours,
    cHelperRings,
    cHelperParities,
    cHelperCIP,
    cHelperSymmetrySimple,
    cHelperSymmetryStereoHeterotopicity
  };

  static String ring(int type, int h, int word) {
    StereoMolecule m = new StereoMolecule();
    for (int i = 0; i < 4; i++) {
      int c = m.addAtom(6), x = m.addAtom(i == 0 ? 17 : 9);
      double t = Math.PI * i / 2;
      m.getAtomCoordinates(c).set(1.5 * Math.cos(t), 1.5 * Math.sin(t), 0);
      m.getAtomCoordinates(x).set(2.7 * Math.cos(t), 2.7 * Math.sin(t), 0);
      m.addBond(c, x, (word & 1 << i) == 0 ? cBondTypeDown : cBondTypeUp);
      m.setAtomESR(c, type, i == 2 ? 1 : 0);
    }
    for (int i = 0; i < 4; i++) m.addBond(2 * i, 2 * ((i + 1) % 4));
    if (h != 0) m.ensureHelperArrays(h);
    return new Canonizer(m).getIDCode();
  }

  @Test
  void flip() {
    for (int t : new int[] {cESRTypeAnd, cESRTypeOr})
      for (int h : HELPERS)
        for (int w : new int[] {0, 1, 4, 5}) {
          String k = ring(t, h, w);
          assertEquals(!PIN, k.equals(ring(t, h, w ^ 4)));
          assertEquals(!PIN, k.equals(ring(t, h, w ^ 11)));
        }
  }

  @Test
  void controls() {
    Set<String> seen = new HashSet<>();
    for (int t : new int[] {cESRTypeAnd, cESRTypeOr})
      for (int w : new int[] {0, 1}) {
        String k = ring(t, cHelperCIP, w);
        assertTrue(seen.add(k));
        assertEquals(k, ring(t, cHelperCIP, w ^ 15));
      }
  }
}
