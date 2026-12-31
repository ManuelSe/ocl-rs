import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class FourLigandTest {
  private static Reaction parse(String s) throws Exception {
    var p = new SmilesParser(SmilesParser.MODE_SINGLE_DOT_SEPARATOR);
    p.setRandomSeed(19);
    return p.parseReaction(s);
  }

  private static void check(StereoMolecule m, int expected, boolean ring) {
    m.ensureHelperArrays(Molecule.cHelperCIP);
    int[] elements = ring ? new int[] {0, 9, 17, 7, 8, 6, 6} : new int[] {0, 9, 17, 35, 53, 6};
    int[] idx = new int[elements.length];
    Arrays.fill(idx, -1);
    assertEquals(elements.length - 1, m.getAtoms());
    for (int i = 0; i < m.getAtoms(); i++) {
      int map = m.getAtomMapNo(i);
      assertTrue(map > 0 && map < idx.length);
      assertEquals(-1, idx[map]);
      idx[map] = i;
      assertEquals(elements[map], m.getAtomicNo(i));
    }
    int center = idx[5];
    assertEquals(4, m.getConnAtoms(center));
    assertEquals(0, m.getImplicitHydrogens(center));
    for (int j = 1; j <= 4; j++) {
      assertTrue(m.getBond(center, idx[j]) >= 0);
      for (int i = 1; i < j; i++) if (idx[i] > idx[j]) expected = 3 - expected;
    }
    assertEquals(expected, m.getAtomParity(center));
  }

  private static void both(String a, String b, int p, boolean ring) throws Exception {
    var r = parse(a + ">>" + b);
    var smiles = IsomericSmilesCreator.createReactionSmiles(r);
    var code = ReactionEncoder.encode(r, false, ReactionEncoder.INCLUDE_MAPPING);
    for (Reaction rx :
        new Reaction[] {
          r, parse(smiles), ReactionEncoder.decode(code, false), ReactionEncoder.decode(code, true)
        }) {
      check(rx.getReactant(0), p, ring);
      check(rx.getProduct(0), 3 - p, ring);
      assertNotEquals(rx.getReactant(0).getIDCode(), rx.getProduct(0).getIDCode());
    }
  }

  @Test
  void allOrders() throws Exception {
    // The four choices of first ligand, followed by the three cyclic orders
    // preserving handedness. Swap the final two ligands for the other hand.
    String[] labels = {"", "[F:1]", "[Cl:2]", "[Br:3]", "[I:4]"};
    for (String even :
        List.of(
            "1234", "1342", "1423", "2143", "2431", "2314", "3124", "3241", "3412", "4132", "4321",
            "4213")) {
      String a = labels[even.charAt(0) - '0'],
          b = labels[even.charAt(1) - '0'],
          c = labels[even.charAt(2) - '0'],
          d = labels[even.charAt(3) - '0'];
      for (boolean first : new boolean[] {false, true}) {
        String prefix = first ? "[C@:5](" + a + ")" : a + "[C@:5]";
        String x = prefix + "(" + b + ")(" + c + ")" + d;
        String y = prefix + "(" + b + ")(" + d + ")" + c;
        both(x, y, 2, false);
        both(y.replace("@", "@@"), x.replace("@", "@@"), 2, false);
      }
    }
  }

  @Test
  void ringToken() throws Exception {
    for (String digit : List.of("1", "%12")) {
      String end = "([Cl:2])[NH:3][CH2:6][O:4]" + digit;
      String start = "[C@:5]" + digit + "([F:1])" + end;
      String opened = "[F:1][C@:5]" + digit + end;
      String closed = "[O:4]" + digit + "[CH2:6][NH:3][C@:5]" + digit + "([Cl:2])[F:1]";
      both(start, opened, 1, true);
      both(opened, closed, 2, true);
      both(closed, start.replace("@", "@@"), 1, true);
    }
  }
}
