import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.Reaction;
import com.actelion.research.chem.reaction.ReactionEncoder;
import org.junit.jupiter.api.Test;

class BranchedAlkeneTest {
  // Cl outranks F and I outranks Br, regardless of map numbers.
  private static final String[] ELEMENT = {"F", "Cl", "Br", "I", "C", "C"};

  private static int map(int i, int mode) {
    return (mode & 64) == 0 ? i + 1 : 20 - i;
  }

  private static String atom(int i, int mode) {
    return "[" + ELEMENT[i] + ":" + map(i, mode) + "]";
  }

  private static String side(int mode, boolean e) {
    boolean reverse = (mode & 1) != 0;
    int left = reverse ? 2 : 0, right = reverse ? 0 : 2;
    int start = left + ((mode >> 1) & 1), finish = right + ((mode >> 2) & 1);
    // A change of the marked substituent at one end reverses the relation.
    boolean slash = (mode & 8) == 0;
    boolean across = e ^ (start % 2 == 0) ^ (finish % 2 == 0);
    String first = slash ? "/" : "\\";
    String last = slash == across ? "/" : "\\";
    String adjacent = (mode & 16) == 0 ? "" : first;
    String opposite = (mode & 32) == 0 ? "" : (last.equals("/") ? "\\" : "/");
    return atom(start, mode)
        + first
        + atom(reverse ? 5 : 4, mode)
        + "("
        + adjacent
        + atom(start ^ 1, mode)
        + ")="
        + atom(reverse ? 4 : 5, mode)
        + "("
        + opposite
        + atom(finish ^ 1, mode)
        + ")"
        + last
        + atom(finish, mode);
  }

  private static void check(StereoMolecule m, int mode, boolean e) {
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(6, m.getAtoms());
    assertEquals(5, m.getBonds());
    int[] ids = new int[6];
    for (int i = 0; i < 6; i++) {
      int j = 0;
      while (j < 6 && m.getAtomMapNo(j) != map(i, mode)) j++;
      assertTrue(j < 6);
      assertEquals(ELEMENT[i], m.getAtomLabel(j));
      ids[i] = j;
    }
    for (int i = 0; i < 4; i++) assertEquals(1, m.getBondOrder(m.getBond(ids[i], ids[4 + i / 2])));
    int b = m.getBond(ids[4], ids[5]);
    assertEquals(2, m.getBondOrder(b));
    assertEquals(e ? cBondCIPParityEorP : cBondCIPParityZorM, m.getBondCIPParity(b));
    boolean flip = (ids[0] < ids[1]) ^ (ids[2] < ids[3]);
    assertEquals(e ^ flip ? cBondParityEor1 : cBondParityZor2, m.getBondParity(b));
  }

  private static Reaction parse(String text) throws Exception {
    SmilesParser parser = new SmilesParser(SmilesParser.MODE_SINGLE_DOT_SEPARATOR);
    parser.setRandomSeed(19);
    return parser.parseReaction(text);
  }

  @Test
  void exchange() throws Exception {
    for (int mode = 0; mode < 256; mode++) {
      boolean e = (mode & 128) == 0;
      Reaction r = parse(side(mode, e) + ">>" + side(mode ^ 63, !e));
      check(r.getReactant(0), mode, e);
      check(r.getProduct(0), mode, !e);
      Reaction copy = parse(IsomericSmilesCreator.createReactionSmiles(r));
      check(copy.getReactant(0), mode, e);
      check(copy.getProduct(0), mode, !e);
      for (int flags : new int[] {ReactionEncoder.INCLUDE_ALL, ReactionEncoder.INCLUDE_MAPPING}) {
        String code = ReactionEncoder.encode(r, false, flags);
        Reaction decoded = ReactionEncoder.decode(code, false);
        check(decoded.getReactant(0), mode, e);
        check(decoded.getProduct(0), mode, !e);
      }
    }
  }
}
