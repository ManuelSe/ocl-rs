import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class UniformRingTest {
  private static final boolean PIN = true;

  private static StereoMolecule parse(String s) {
    var parser = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES);
    parser.setRandomSeed(19);
    var m = parser.parseMolecule(s);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static String smiles(int n, int w) {
    var s = new StringBuilder("F");
    for (int i = 0; i < n; i++) {
      boolean end = i == 0 || i + 1 == n;
      s.append(((((w >> i) & 1) == 1) ^ end) ? "[C@H]" : "[C@@H]");
      s.append(i == 0 ? "1" : end ? "1F" : "(F)");
    }
    return s.toString();
  }

  // An isomorphism of two cycles must send the first vertex to some
  // offset and preserve or reverse the direction all the way round.
  private static int orbit(int n, int word) {
    int smallest = word;
    for (int offset = 0; offset < n; offset++) {
      int forward = 0, backward = 0;
      for (int i = 0; i < n; i++) {
        forward |= (word >> ((offset + i) % n) & 1) << i;
        backward |= (1 ^ (word >> ((offset + n - i) % n) & 1)) << i;
      }
      smallest = Math.min(smallest, Math.min(forward, backward));
    }
    return smallest;
  }

  @Test
  void chiralPatterns() {
    var results = new ArrayList<Integer>();
    for (int n : new int[] {6, 9, 10}) {
      int mask = (1 << n) - 1;
      int count = 0, known = 0, centers = 0, lost = 0, exported = 0;
      var classes = new HashMap<Integer, String>();
      for (int w = 0; w <= mask; w++) {
        int key = orbit(n, w);
        int mirror = orbit(n, w ^ mask);
        if (key == mirror) continue;
        count++;
        var m = parse(smiles(n, w));
        String id = m.getIDCode();
        assertEquals(id, classes.computeIfAbsent(key, k -> id));
        assertNotEquals(id, classes.get(mirror));
        if (m.getChirality() == cChiralityKnownEnantiomer) known++;
        else assertEquals(cChiralityNotChiral, m.getChirality());
        int real = 0;
        for (int a = 0; a < m.getAtoms(); a++) if (m.isAtomStereoCenter(a)) real++;
        assertEquals(m.getStereoCenterCount(), real);
        if (real == n) centers++;
        else assertEquals(0, real);
        String back = new IDCodeParser().getCompactMolecule(id).getIDCode();
        String out = parse(IsomericSmilesCreator.createSmiles(m)).getIDCode();
        if (!id.equals(back)) {
          assertEquals(parse(smiles(n, w ^ mask)).getIDCode(), back);
          lost++;
        }
        if (!id.equals(out)) {
          assertEquals(parse(smiles(n, w ^ mask)).getIDCode(), out);
          exported++;
        }
      }
      results.addAll(List.of(count, known, centers, lost, exported));
    }
    assertEquals(
        PIN
            ? List.of(12, 0, 0, 0, 0, 252, 0, 0, 18, 0, 600, 0, 0, 40, 20)
            : List.of(12, 12, 12, 0, 0, 252, 252, 252, 0, 0, 600, 600, 600, 0, 0),
        results);
  }

  @Test
  void superimposable() {
    int count = 0;
    for (int n = 3; n <= 8; n++) {
      int mask = (1 << n) - 1;
      for (int w = 0; w <= mask; w++) {
        if (orbit(n, w) != orbit(n, w ^ mask)) continue;
        count++;
        var m = parse(smiles(n, w));
        assertEquals(cChiralityNotChiral, m.getChirality());
        assertEquals(0, m.getStereoCenterCount());
        assertEquals(m.getIDCode(), parse(smiles(n, w ^ mask)).getIDCode());
        assertEquals(
            m.getIDCode(), new IDCodeParser().getCompactMolecule(m.getIDCode()).getIDCode());
      }
    }
    assertEquals(368, count);
  }
}
