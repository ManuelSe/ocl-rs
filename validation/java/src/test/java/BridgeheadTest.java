import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.reaction.ReactionEncoder.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class BridgeheadTest {
  private static final int[][] ORDERS = {
    {0, 1, 2}, {1, 2, 0}, {2, 0, 1}, {0, 2, 1}, {2, 1, 0}, {1, 0, 2}
  };

  static String arm(int i, boolean forward) {
    String a = new String[] {"[S:4]", "[O:300]", "[NH:999]"}[i];
    String b = "[CH2:" + (17 + i) + "]";
    return forward ? a + b : b + a;
  }

  // Both ends rank the S arm first, then O, N, and H.
  static String form(boolean forward, int order, boolean swap, boolean r) {
    int[] p = ORDERS[order];
    boolean at = r ^ !forward ^ (order >= 3);
    String root = "[C" + (at ? "@" : "@@") + "H:" + (forward ? 2 : 3) + "]1%12";
    String far = "[C" + (at ^ swap ? "@" : "@@") + "H:" + (forward ? 3 : 2) + "]";
    String first = arm(p[0], !forward) + "1", second = arm(p[1], !forward) + "%12";
    return root
        + arm(p[2], forward)
        + far
        + "("
        + (swap ? second : first)
        + ")"
        + (swap ? first : second);
  }

  static String verify(StereoMolecule m, boolean r) {
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(8, m.getAllAtoms());
    assertEquals(9, m.getAllBonds());
    int[] map = {2, 3, 4, 300, 999, 17, 18, 19};
    int[] atoms = new int[8];
    for (int i = 0; i < 8; i++) {
      int a = 0;
      while (a < 8 && m.getAtomMapNo(a) != map[i]) a++;
      assertTrue(a < 8, "missing map " + map[i]);
      atoms[i] = a;
      assertEquals(new int[] {6, 6, 16, 8, 7, 6, 6, 6}[i], m.getAtomicNo(a));
      assertEquals(new int[] {1, 1, 0, 0, 1, 2, 2, 2}[i], m.getImplicitHydrogens(a));
    }
    for (int i = 0; i < 3; i++) {
      for (int[] edge : new int[][] {{0, 2 + i}, {2 + i, 5 + i}, {5 + i, 1}}) {
        int b = m.getBond(atoms[edge[0]], atoms[edge[1]]);
        assertTrue(b >= 0);
        assertEquals(1, m.getBondOrder(b));
      }
    }
    for (int j = 0; j < 2; j++) {
      int a = atoms[j];
      assertEquals(cESRTypeAbs, m.getAtomESRType(a));
      assertFalse(m.isAtomParityPseudo(a));
      assertEquals(r == (j == 0) ? cAtomCIPParityRorM : cAtomCIPParitySorP, m.getAtomCIPParity(a));
    }
    return m.getIDCode();
  }

  @Test
  void bothEnds() throws Exception {
    var p = new SmilesParser(SmilesParser.MODE_SINGLE_DOT_SEPARATOR);
    p.setRandomSeed(19);
    String[] ids = new String[2];
    for (int k = 0; k < 6; k++)
      for (boolean forward : new boolean[] {true, false})
        for (boolean swap : new boolean[] {true, false})
          for (boolean r : new boolean[] {true, false})
            for (boolean same : new boolean[] {true, false}) {
              String text =
                  form(forward, k, swap, r) + ">>" + form(!forward, (k + 1) % 6, !swap, same == r);
              var rxn = p.parseReaction(text);
              for (int stage = 0; stage < 4; stage++) {
                if (stage != 0) {
                  int mode = stage == 1 ? INCLUDE_ALL : INCLUDE_MAPPING;
                  rxn = decode(encode(p.parseReaction(text), false, mode), stage == 3);
                }
                assertEquals(1, rxn.getReactants());
                assertEquals(1, rxn.getProducts());
                String left = verify(rxn.getReactant(0), r);
                String right = verify(rxn.getProduct(0), same == r);
                if (ids[r ? 0 : 1] == null) ids[r ? 0 : 1] = left;
                assertEquals(ids[r ? 0 : 1], left);
                assertEquals(same, left.equals(right));
              }
            }
    assertNotEquals(ids[0], ids[1]);
  }
}
