import static org.junit.jupiter.api.Assertions.*;
import static com.actelion.research.chem.Molecule.*;

import com.actelion.research.chem.IsomericSmilesCreator;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.reaction.Reaction;
import org.junit.jupiter.api.Test;

class RingMethineTest {
  private static final int[][] MAPS = {
    {1, 37, 999}, {1, 999, 37}, {37, 1, 999},
    {37, 999, 1}, {999, 1, 37}, {999, 37, 1}
  };

  // F > O > N > H. Forward forms use an odd permutation of these priorities.
  private static String form(int kind, int[] maps, boolean r, String ring) {
    String f = "[F:" + maps[0] + "]";
    String o = "[O:" + maps[1] + "]";
    String n = "[NH:" + maps[2] + "]";
    String c = (r == (kind % 2 == 0) ? "[C@H:2]" : "[C@@H:2]") + ring;
    String a = o + "[CH2:4][CH2:5]" + n;
    String b = n + "[CH2:5][CH2:4]" + o;
    return switch (kind) {
      case 0 -> f + c + a + ring;
      case 1 -> f + c + b + ring;
      case 2 -> o + ring + "[CH2:4][CH2:5]" + n + c + f;
      case 3 -> n + ring + "[CH2:5][CH2:4]" + o + c + f;
      case 4 -> c + "(" + f + ")" + a + ring;
      case 5 -> c + "(" + f + ")" + b + ring;
      default -> throw new IllegalArgumentException();
    };
  }

  private static String check(StereoMolecule m, int[] maps, boolean r) {
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(6, m.getAllAtoms());
    assertEquals(6, m.getAllBonds());
    int[] order = {2, maps[0], maps[1], 4, 5, maps[2]};
    int[] element = {6, 9, 8, 6, 6, 7};
    int[] ix = new int[6];
    for (int i = 0; i < order.length; i++) {
      int found = -1;
      for (int j = 0; j < m.getAtoms(); j++)
        if (m.getAtomMapNo(j) == order[i]) found = j;
      assertTrue(found >= 0);
      assertEquals(element[i], m.getAtomicNo(found));
      ix[i] = found;
    }
    for (int j : new int[]{1, 2, 5}) assertTrue(m.getBond(ix[0], ix[j]) >= 0);
    for (int j = 2; j < 5; j++) assertTrue(m.getBond(ix[j], ix[j+1]) >= 0);
    assertEquals(1, m.getImplicitHydrogens(ix[0]));
    int expected = r ? cAtomCIPParityRorM : cAtomCIPParitySorP;
    assertEquals(expected, m.getAtomCIPParity(ix[0]));
    return m.getIDCode();
  }

  @Test void openingClosingAndInitialHydrogen() throws Exception {
    var p = new SmilesParser(SmilesParser.MODE_SINGLE_DOT_SEPARATOR);
    p.setRandomSeed(19);
    String[] ids = new String[2];
    for (int[] maps : MAPS)
      for (int k = 0; k < 6; k++)
        for (boolean r : new boolean[]{true, false})
          for (boolean keep : new boolean[]{true, false}) {
            String left = form(k, maps, r, "1");
            String right = form((k+3)%6, maps, keep == r, "%12");
            Reaction rxn = p.parseReaction(left + ">>" + right);
            for (int stage = 0; stage < 2; stage++) {
              assertEquals(1, rxn.getReactants());
              assertEquals(1, rxn.getProducts());
              String a = check(rxn.getReactant(0), maps, r);
              String b = check(rxn.getProduct(0), maps, keep == r);
              if (ids[r ? 0 : 1] == null) ids[r ? 0 : 1] = a;
              assertEquals(ids[r ? 0 : 1], a);
              assertEquals(keep, a.equals(b));
              if (stage == 0)
                rxn = p.parseReaction(IsomericSmilesCreator.createReactionSmiles(rxn));
            }
          }
    assertNotEquals(ids[0], ids[1]);
  }
}
