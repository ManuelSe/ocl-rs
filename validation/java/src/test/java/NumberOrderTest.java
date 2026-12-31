import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class NumberOrderTest {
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

  static String chain(int type, int g, int helper, int word) {
    StringBuilder s = new StringBuilder("Cl");
    for (int i = 0; i < 8; i++) s.append((word & (1 << i)) == 0 ? "[C@H](F)" : "[C@@H](F)");
    SmilesParser parser = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES);
    parser.setRandomSeed(119);
    StereoMolecule m = parser.parseMolecule(s + "Cl");
    for (int atom : new int[] {1, 3, 7}) m.setAtomESR(atom, type, g);
    for (int atom : new int[] {5, 11, 15}) m.setAtomESR(atom, type, 1 - g);
    if (helper != 0) m.ensureHelperArrays(helper);
    return new Canonizer(m).getIDCode();
  }

  static String ring(int type, int g, int helper) {
    StereoMolecule m = new StereoMolecule();
    for (int i = 0; i < 6; i++) {
      int c = m.addAtom(6), f = m.addAtom(i == 0 ? 17 : 9);
      double t = Math.PI * i / 3;
      m.getAtomCoordinates(c).set(1.5 * Math.cos(t), 1.5 * Math.sin(t), 0);
      m.getAtomCoordinates(f).set(2.7 * Math.cos(t), 2.7 * Math.sin(t), 0);
      m.addBond(c, f, cBondTypeDown);
      m.setAtomESR(c, type, i == 0 || i == 1 || i == 3 ? g : 1 - g);
    }
    for (int i = 0; i < 6; i++) m.addBond(2 * i, 2 * ((i + 1) % 6));
    if (helper != 0) m.ensureHelperArrays(helper);
    return new Canonizer(m).getIDCode();
  }

  @Test
  void labels() {
    for (int t : new int[] {cESRTypeAnd, cESRTypeOr})
      for (int h : HELPERS) {
        assertEquals(!PIN || t == cESRTypeOr, chain(t, 0, h, 0).equals(chain(t, 1, h, 0)));
        assertEquals(!PIN || t == cESRTypeOr, ring(t, 0, h).equals(ring(t, 1, h)));
      }
  }

  @Test
  void distinguish() {
    Set<String> seen = new HashSet<>();
    for (int t : new int[] {cESRTypeAnd, cESRTypeOr})
      for (int w : new int[] {0, 1, 2, 4, 8, 16, 32, 64, 128}) {
        String id = chain(t, 0, cHelperCIP, w);
        assertTrue(seen.add(id));
        assertEquals(id, chain(t, 0, cHelperCIP, w ^ 11));
        assertEquals(id, chain(t, 0, cHelperCIP, w ^ 164));
      }
  }
}
