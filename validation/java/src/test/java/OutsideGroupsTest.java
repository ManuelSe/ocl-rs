import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class OutsideGroupsTest {
  private static final boolean PIN = true;
  static final int[] SITE = {1, 3, 5, 7, 11, 13},
      BITS = {1, 2, 2, 1, 4, 8},
      GROUP = {0, 1, 1, 0, 1, 0};

  static StereoMolecule make(int word, int type, int swap, int outside) {
    StringBuilder s = new StringBuilder("Cl");
    for (int j = 0; j < 6; j++) {
      if (j == 4) s.append("Cl.Cl");
      s.append((word & BITS[j]) == 0 ? "[C@H](F)" : "[C@@H](F)");
    }
    var p = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES);
    p.setRandomSeed(109);
    var m = p.parseMolecule(s + "Br");
    for (int i = 0; i < 4 + outside; i++) m.setAtomESR(SITE[i], type, GROUP[i] ^ swap);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  static int absolute(int x) {
    return ((x ^ (x >> 1)) & 1) | ((x >> 1) & 6);
  }

  static Set<Integer> expand(int word, Collection<Integer> flips) {
    var words = new HashSet<Integer>();
    words.add(word);
    for (int mask : flips) for (int x : new ArrayList<>(words)) words.add(x ^ mask);
    var keys = new TreeSet<Integer>();
    for (int x : words) keys.add(absolute(x));
    return keys;
  }

  static Set<Integer> decoded(StereoMolecule m, int type) {
    int[] map = m.getCanonizer().getGraphIndexes();
    var d = new IDCodeParserWithoutCoordinateInvention().getCompactMolecule(m.getIDCode());
    d.ensureHelperArrays(cHelperNeighbours);
    Map<Integer, Integer> changes = new TreeMap<>();
    int word = 0;
    for (int j = 0; j < 6; j++) {
      int i = SITE[j], a = map[i], p = d.getAtomParity(a);
      assertTrue(p == 1 || p == 2);
      int l = map[i - (j == 0 || j == 4 ? 1 : 2)], f = map[i + 1], r = map[i + 2];
      boolean hand = (p == 1) ^ (l > f) ^ (l > r) ^ (f > r);
      if (j == 2 || j == 3) assertEquals(hand, (word & BITS[j]) != 0);
      else if (hand) word |= BITS[j];
      if (d.getAtomESRType(a) != cESRTypeAbs) {
        assertEquals(type, d.getAtomESRType(a));
        changes.merge(d.getAtomESRGroup(a), BITS[j], (x, y) -> x | y);
      }
      if (j == 2 || j == 3) {
        int mate = map[SITE[3 - j]];
        assertEquals(d.getAtomESRType(mate), d.getAtomESRType(a));
        assertEquals(d.getAtomESRGroup(mate), d.getAtomESRGroup(a));
      }
    }
    return expand(word, changes.values());
  }

  @Test
  void twoOutside() {
    for (int type : new int[] {cESRTypeAnd, cESRTypeOr}) {
      var ids = new HashMap<Integer, String>();
      assertEquals(PIN, make(0, type, 0, 2).getIDCode().equals(make(4, type, 0, 2).getIDCode()));
      for (int x = 0; x < 16; x++)
        for (int swap = 0; swap < 2; swap++) {
          var m = make(x, type, swap, 2);
          var expected = expand(x, List.of(1 | 8, 2 | 4));
          var observed = decoded(m, type);
          assertEquals(!PIN, expected.equals(observed));
          if (!PIN) {
            int parity = Integer.bitCount(x) & 1;
            assertEquals(ids.computeIfAbsent(parity, k -> m.getIDCode()), m.getIDCode());
          }
        }
      if (!PIN) assertNotEquals(ids.get(0), ids.get(1));
    }
  }

  @Test
  void controls() {
    for (int type : new int[] {cESRTypeAnd, cESRTypeOr})
      for (int outside = 0; outside <= 1; outside++)
        for (int x = 0; x < 16; x++) {
          var m = make(x, type, 0, outside);
          assertEquals(expand(x, List.of(1, outside == 0 ? 2 : 6)), decoded(m, type));
        }
  }
}
