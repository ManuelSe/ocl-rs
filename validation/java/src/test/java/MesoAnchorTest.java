import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class MesoAnchorTest {
  private static final boolean PIN = true;
  private static final String[] HALOGEN = {"F", "Cl", "Br"};
  private static final int[] PAIR = {0, 1, 1, 0};

  private static String marker(int word, int bit) {
    return (word & (1 << bit)) == 0 ? "[C@H]" : "[C@@H]";
  }

  private static StereoMolecule molecule(int n, int word, int type, int offset) {
    StringBuilder s = new StringBuilder();
    for (int i = 0; i < n; i++) {
      s.append('C');
      for (int pair : PAIR)
        s.append(marker(word, 2 * i + pair)).append('(').append(HALOGEN[i]).append(')');
      s.append("C.");
    }
    s.append('I').append(marker(word, 2 * n)).append("(O)C");
    var parser = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES);
    parser.setRandomSeed(19);
    var m = parser.parseMolecule(s.toString());
    if (type != cESRTypeAbs) {
      // A links the external centre to the F outer pair. Each further group
      // links the previous inner pair to the next outer pair. End on ABS.
      m.setAtomESR(10 * n + 1, type, offset);
      for (int i = 0; i < n; i++)
        for (int j = 0; j < 4; j++) {
          int group = i + PAIR[j];
          if (group < n) m.setAtomESR(10 * i + 1 + 2 * j, type, (offset + group) % n);
        }
    }
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  // Reversing one chain interchanges predecessor and successor at every
  // centre. For palindromic markers abba this complements both bits.
  private static int absolute(int n, int word) {
    int result = word >> (2 * n);
    for (int i = 0; i < n; i++)
      result = 2 * result + (((word >> (2 * i)) ^ (word >> (2 * i + 1))) & 1);
    return result;
  }

  private static Set<Integer> expected(int n, int word, int type) {
    int key = absolute(n, word);
    if (type == cESRTypeAbs) return Set.of(key);
    // In absolute coordinates each whole group flip toggles two adjacent
    // bits. These path edges span all even-weight changes.
    var result = new TreeSet<Integer>();
    for (int mask = 0; mask < (1 << (n + 1)); mask++)
      if (Integer.bitCount(mask) % 2 == 0) result.add(key ^ mask);
    return result;
  }

  private static Set<Integer> decoded(StereoMolecule m, int n, int type) {
    int[] map = m.getCanonizer().getGraphIndexes();
    var d = new IDCodeParser().getCompactMolecule(m.getIDCode());
    d.ensureHelperArrays(cHelperCIP);
    assertEquals(m.getIDCode(), d.getIDCode());
    assertEquals(4 * n + 1, d.getStereoCenterCount());
    int word = 0;
    var flips = new HashMap<Integer, Integer>();
    for (int i = 0; i <= n; i++) {
      for (int j = 0; j < (i == n ? 1 : 4); j++) {
        int k = 10 * i + 1 + 2 * j;
        int atom = map[k];
        int parity = d.getAtomParity(atom);
        assertTrue(parity == cAtomParity1 || parity == cAtomParity2);
        // Express local parity in input order (previous, branch, next, H).
        int a = map[k - (j == 0 ? 1 : 2)], b = map[k + 1], c = map[k + 2];
        if ((a > b) ^ (a > c) ^ (b > c)) parity = 3 - parity;
        int bit = 1 << (2 * i + PAIR[j]);
        boolean hand = parity == cAtomParity1;
        int group = d.getAtomESRType(atom) == cESRTypeAbs ? -1 : d.getAtomESRGroup(atom);
        if (group >= 0) assertEquals(type, d.getAtomESRType(atom));
        if (j < 2) {
          if (hand) word |= bit;
          if (group >= 0) flips.merge(group, bit, (x, y) -> x | y);
        } else {
          assertEquals(hand, (word & bit) != 0);
          int mate = map[10 * i + 1 + 2 * (3 - j)];
          assertEquals(d.getAtomESRType(mate), d.getAtomESRType(atom));
          if (group >= 0) assertEquals(d.getAtomESRGroup(mate), group);
        }
      }
    }
    if (type == cESRTypeAbs) assertTrue(flips.isEmpty());
    var words = new ArrayList<Integer>();
    words.add(word);
    for (int flip : flips.values())
      for (int i = words.size() - 1; i >= 0; i--) words.add(words.get(i) ^ flip);
    var result = new TreeSet<Integer>();
    for (int alternative : words) result.add(absolute(n, alternative));
    return result;
  }

  private static void check(int n, int type) {
    var identities = new HashMap<String, Set<Integer>>();
    boolean abs = type == cESRTypeAbs;
    String zero = null;
    for (int word = 0; word < (1 << (2 * n + 1)); word++) {
      var expected = expected(n, word, type);
      String first = null;
      for (int offset = 0; offset < (abs ? 1 : n); offset++) {
        var m = molecule(n, word, type, offset);
        String id = m.getIDCode();
        assertEquals(expected, decoded(m, n, type), "word " + word);
        if (first != null) assertEquals(first, id);
        first = id;
        assertEquals(expected, identities.computeIfAbsent(id, unused -> expected));
      }
      if (word == 0) zero = first;
      // On the pin, flipping B splits equivalent representatives (canonical-010).
      if (!abs && word == 6) assertEquals(PIN, !first.equals(zero));
      if (!abs && word == (1 | (1 << (2 * n)))) assertEquals(zero, first);
    }
    assertEquals(abs ? 1 << (n + 1) : 2, new HashSet<>(identities.values()).size());
    assertEquals(abs ? 1 << (n + 1) : PIN ? 1 << n : 2, identities.size());
  }

  @Test
  void absoluteControls() {
    for (int n : new int[] {2, 3}) check(n, cESRTypeAbs);
  }

  @Test
  void anchoredGroups() {
    for (int n : new int[] {2, 3})
      for (int type : new int[] {cESRTypeAnd, cESRTypeOr}) check(n, type);
  }
}
