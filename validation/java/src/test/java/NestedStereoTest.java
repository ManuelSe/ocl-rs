import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class NestedStereoTest {
  private static final boolean PIN = true;

  static int count(int levels) {
    return 1 << (1 << levels);
  }

  static int inv(int depth, int key) {
    if (depth == 0) return 1 - key;
    int width = count(depth - 1);
    return width * inv(depth - 1, key % width) + inv(depth - 1, key / width);
  }

  static int centers(int depth, int key) {
    if (depth == 0) return 1;
    int n = count(depth - 1);
    return centers(depth - 1, key / n) + centers(depth - 1, key % n) + (key / n == key % n ? 0 : 1);
  }

  static String arm(int depth, int key, int mask, int index) {
    if (depth == 0) return key == 0 ? "[C@H](F)C" : "[C@@H](F)C";
    int n = count(depth - 1);
    String left = arm(depth - 1, key / n, mask, 2 * index);
    String right = arm(depth - 1, key % n, mask, 2 * index + 1);
    boolean flip = (mask & (1 << (index - 1))) != 0;
    return (flip ? "[C@@]" : "[C@]")
        + "("
        + (depth == 2 ? "I" : "Cl")
        + ")"
        + "(C"
        + (flip ? right : left)
        + ")C"
        + (flip ? left : right);
  }

  static StereoMolecule molecule(int depth, int key, int mask) {
    return new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES)
        .parseMolecule("Br" + arm(depth, key, mask, 1));
  }

  static int relative(StereoMolecule m) {
    int n = 0;
    for (int i = 0; i < m.getAtoms(); i++) if (m.getAtomESRType(i) != cESRTypeAbs) n++;
    return n;
  }

  @Test
  void nestedMirrors() {
    Set<String> all = new HashSet<>();
    int wrong = 0, split = 0, changed = 0;
    for (int key = 0; key < 256; key++) {
      String first = null;
      for (int mask : new int[] {0, 127, (37 * key) % 128}) {
        var m = molecule(3, key, mask);
        m.ensureHelperArrays(cHelperCIP);
        int expected = (inv(3, key) == key) ? cChiralityMeso | 1 : cChiralityKnownEnantiomer;
        if (expected != m.getChirality()) wrong++;
        assertEquals(centers(3, key), m.getStereoCenterCount());
        assertEquals(0, relative(m));
        String code = m.getIDCode();
        if (first == null) first = code;
        if (!code.equals(first)) split++;
        if (all.add(code)) {
          var copy = new IDCodeParser().getCompactMolecule(code);
          copy.ensureHelperArrays(cHelperCIP);
          assertEquals(code, copy.getIDCode());
          assertEquals(centers(3, key), copy.getStereoCenterCount());
          changed += relative(copy);
        }
      }
    }
    assertEquals(
        List.of(PIN ? 257 : 256, PIN ? 26 : 0, PIN ? 1 : 0, PIN ? 3 : 0),
        List.of(all.size(), wrong, split, changed));
  }

  @Test
  void twoLevels() {
    Set<String> all = new HashSet<>();
    for (int key = 0; key < 16; key++) {
      int mirror = inv(2, key);
      assertEquals(key, inv(2, mirror));
      String first = null;
      for (int mask = 0; mask < 8; mask++) {
        var m = molecule(2, key, mask);
        m.ensureHelperArrays(cHelperCIP);
        assertEquals(
            key == mirror ? cChiralityMeso | 1 : cChiralityKnownEnantiomer, m.getChirality());
        assertEquals(centers(2, key), m.getStereoCenterCount());
        if (first == null) first = m.getIDCode();
        assertEquals(first, m.getIDCode());
        all.add(first);
      }
    }
    assertEquals(16, all.size());
  }
}
