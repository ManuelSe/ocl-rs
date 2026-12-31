import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.Reaction;
import com.actelion.research.chem.reaction.ReactionEncoder;
import org.junit.jupiter.api.Test;

class ConjugatedDirectionTest {
  // Fluorine at map 1, chlorine at 8. The six remaining atoms are CH.
  static String chain(int mask, boolean reverse) {
    StringBuilder out = new StringBuilder();
    for (int i = 0; i < 8; i++) {
      int map = reverse ? 8 - i : 1 + i;
      if (i > 0) {
        if ((i & 1) == 0) out.append('=');
        else {
          int k = reverse ? 3 - i / 2 : i / 2;
          out.append((((mask >> k) & 1) == 1) ^ reverse ? '/' : '\\');
        }
      }
      out.append('[')
          .append(map == 1 ? "F" : map == 8 ? "Cl" : "CH")
          .append(':')
          .append(map)
          .append(']');
    }
    return out.toString();
  }

  static Reaction parse(String text) throws Exception {
    SmilesParser parser = new SmilesParser(SmilesParser.MODE_SINGLE_DOT_SEPARATOR);
    parser.setRandomSeed(19);
    return parser.parseReaction(text);
  }

  static void check(StereoMolecule m, int mask, int edit) {
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(8, m.getAtoms());
    assertEquals(7, m.getBonds());
    int[] atom = new int[9];
    java.util.Arrays.fill(atom, -1);
    for (int j = 0; j < 8; j++) {
      int map = m.getAtomMapNo(j);
      assertTrue(map >= 1 && map <= 8);
      assertEquals(-1, atom[map]);
      atom[map] = j;
      assertEquals(map == 1 ? 9 : map == 8 ? 17 : 6, m.getAtomicNo(j));
    }
    for (int i = 1; i < 8; i++) {
      int b = m.getBond(atom[i], atom[i + 1]);
      assertTrue(b >= 0);
      assertEquals((i & 1) == 0 ? 2 : 1, m.getBondOrder(b));
      if ((i & 1) == 1) continue;
      int k = i / 2 - 1;
      boolean sameMarks = (((mask >> k) ^ (mask >> (k + 1))) & 1) == 0;
      boolean adjacent = edit == k || edit == k + 1;
      // The only heavy neighbor on each end outranks hydrogen.
      assertEquals(sameMarks ^ adjacent ? cBondParityEor1 : cBondParityZor2, m.getBondParity(b));
    }
  }

  @Test
  void sharedDirection() throws Exception {
    for (int mask = 0; mask < 16; mask++)
      for (int edit = 1; edit <= 2; edit++) {
        Reaction source = parse(chain(mask, false) + ">>" + chain(mask ^ (1 << edit), true));
        String smiles = IsomericSmilesCreator.createReactionSmiles(source);
        String code = ReactionEncoder.encode(source, false, ReactionEncoder.INCLUDE_MAPPING);
        for (Reaction r :
            new Reaction[] {
              source,
              parse(smiles),
              ReactionEncoder.decode(code, false),
              ReactionEncoder.decode(code, true)
            }) {
          check(r.getReactant(0), mask, -1);
          check(r.getProduct(0), mask, edit);
        }
      }
  }
}
