import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ChiralityAuditTest {
  // chirality-001. The pin accepts incompatible local reflections.
  private static final int TWO_PAIRS = cChiralityMeso;

  private static String arm(String x, boolean invert) {
    return (invert ? "[C@@H](" : "[C@H](") + x + ")C";
  }

  private static StereoMolecule read(String smiles) {
    var m = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES).parseMolecule(smiles);
    assertNotNull(m, smiles);
    assertFalse(m.isFragment());
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static void check(StereoMolecule m, int centers, int expected) {
    m.ensureHelperArrays(cHelperAll);
    assertEquals(centers, m.getStereoCenterCount());
    assertEquals(expected, m.getChirality() & ~cChiralityIsomerCountMask);
    for (int i = 0; i < m.getAtoms(); i++)
      if (m.isAtomStereoCenter(i)) {
        assertEquals(cESRTypeAbs, m.getAtomESRType(i));
        assertTrue(m.getAtomParity(i) == cAtomParity1 || m.getAtomParity(i) == cAtomParity2);
      }
  }

  @Test
  void twoPairs() {
    for (String other : List.of("Cl", "Br", "O")) {
      String[] arms = {arm("F", false), arm("F", true), arm(other, false), arm(other, true)};
      var ids = new String[2];
      int count = 0;
      for (int a = 0; a < 4; a++)
        for (int b = 0; b < 4; b++)
          for (int c = 0; c < 4; c++)
            for (int d = 0; d < 4; d++) {
              int[] order = {a, b, c, d};
              if (Arrays.stream(order).distinct().count() != 4) continue;
              int swaps = 0;
              for (int i = 1; i < 4; i++)
                for (int j = 0; j < i; j++) if (order[j] > order[i]) swaps++;
              for (int t = 0; t < 2; t++) {
                var m =
                    read(
                        (t == 0 ? "[C@]" : "[C@@]")
                            + "("
                            + arms[a]
                            + ")("
                            + arms[b]
                            + ")("
                            + arms[c]
                            + ")"
                            + arms[d]);
                int key = (swaps + t) % 2;
                if (ids[key] == null) ids[key] = m.getIDCode();
                assertEquals(ids[key], m.getIDCode());
                assertTrue(m.isAtomStereoCenter(0));
                for (int i = 0; i < 4; i++)
                  assertEquals(
                      order[i] % 2 == 0 ? cAtomCIPParityRorM : cAtomCIPParitySorP,
                      m.getAtomCIPParity(1 + 3 * i));
                check(m, 5, TWO_PAIRS);
                var decoded = new IDCodeParser().getCompactMolecule(ids[key]);
                check(decoded, 5, TWO_PAIRS);
                assertEquals(ids[key], decoded.getIDCode());
                m.swapAtoms(0, 7);
                check(m, 5, TWO_PAIRS);
                assertEquals(ids[key], m.getIDCode());
                count++;
              }
            }
      assertEquals(48, count);
      assertNotEquals(ids[0], ids[1]);
    }
  }

  @Test
  void fewerPairs() {
    for (String other : List.of("Cl", "Br", "O")) {
      var ids = new HashSet<String>();
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) {
          if (i == 1 && j == 1) continue;
          String suffix =
              "("
                  + arm("F", i > 0)
                  + ")("
                  + arm("F", i > 1)
                  + ")("
                  + arm(other, j > 0)
                  + ")"
                  + arm(other, j > 1);
          var m = read("[C@]" + suffix);
          check(m, 4, cChiralityKnownEnantiomer);
          assertFalse(m.isAtomStereoCenter(0));
          assertEquals(m.getIDCode(), read("[C@@]" + suffix).getIDCode());
          assertEquals(m.getIDCode(), read("C" + suffix).getIDCode());
          assertTrue(ids.add(m.getIDCode()));
        }
      assertEquals(8, ids.size());
      var meso = read("[C@](Br)(Cl)(" + arm(other, false) + ")" + arm(other, true));
      check(meso, 3, cChiralityMeso);
      assertEquals(
          meso.getIDCode(),
          read("[C@@](Br)(Cl)(" + arm(other, true) + ")" + arm(other, false)).getIDCode());
    }
  }

  @Test
  void equivalentArms() {
    var ids = new HashSet<String>();
    for (int mask = 0; mask < 16; mask++) {
      if (Integer.bitCount(mask) != 2) continue;
      String smiles = "C";
      for (int i = 0; i < 4; i++)
        smiles +=
            i < 3 ? "(" + arm("F", (mask >> i & 1) == 1) + ")" : arm("F", (mask >> i & 1) == 1);
      var m = read(smiles);
      check(m, 4, cChiralityMeso);
      assertFalse(m.isAtomStereoCenter(0));
      ids.add(m.getIDCode());
    }
    assertEquals(1, ids.size());
  }
}
