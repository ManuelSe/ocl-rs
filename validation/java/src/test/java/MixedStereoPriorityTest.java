import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class MixedStereoPriorityTest {
  private static final int R = cAtomCIPParityRorM, S = cAtomCIPParitySorP;
  private static final int E = cBondCIPParityEorP, Z = cBondCIPParityZorM;

  private record Arm(int mass, int geometry, int site) {
    String smiles(int n) {
      return "["
          + (mass == 13 ? "13" : "")
          + (site == R ? "C@H]" : "C@@H]")
          + "(F)"
          + "C".repeat(n)
          + (geometry == Z ? "/C=C\\F" : "/C=C/F");
    }
  }

  // Descending priority. A carbon-13 arm wins before Z/E, and Z wins before R/S.
  private static final Arm[] ARMS = {
    new Arm(13, Z, R), new Arm(13, Z, S), new Arm(13, E, R), new Arm(13, E, S),
    new Arm(0, Z, R), new Arm(0, Z, S), new Arm(0, E, R), new Arm(0, E, S)
  };

  private static StereoMolecule read(String center, int a, int b, int n) {
    String input = "Br" + center + "(Cl)(" + ARMS[a].smiles(n) + ")" + ARMS[b].smiles(n);
    var m = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES).parseMolecule(input);
    assertNotNull(m, input);
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(13 + 2 * n, m.getAtoms());
    assertFalse(m.isFragment());
    return m;
  }

  private static void checkArm(StereoMolecule m, int site, int v, int w, Arm expected) {
    assertEquals(expected.mass, m.getAtomMass(site));
    assertEquals(expected.site, m.getAtomCIPParity(site));
    int bond = m.getBond(v, w);
    assertEquals(2, m.getBondOrder(bond));
    assertEquals(expected.geometry, m.getBondCIPParity(bond));
  }

  private static void center(StereoMolecule m, int atom, int a, int b, boolean inverted) {
    // Br, Cl, higher arm, lower arm gives S with @. A single swap gives R.
    int expected = a == b ? cAtomCIPParityNone : (a < b) != inverted ? S : R;
    assertEquals(
        expected,
        m.getAtomCIPParity(atom),
        () -> ARMS[a] + " vs " + ARMS[b] + ", inverted=" + inverted + ", atoms=" + m.getAtoms());
    assertEquals(a != b, m.isAtomStereoCenter(atom));
    assertEquals(a == b, m.getAtomParity(atom) == cAtomParityNone);
    assertEquals(a == b ? 2 : 3, m.getStereoCenterCount());
    assertFalse(m.isAtomParityPseudo(atom));
    assertFalse(m.getCanonizer().hasCIPParityDistinctionProblem());
    assertEquals(
        (a ^ b) == 1 ? cChiralityMeso : cChiralityKnownEnantiomer,
        m.getChirality() & ~cChiralityIsomerCountMask);
  }

  private static String verify(StereoMolecule m, int a, int b, int n, boolean inverted) {
    int other = 8 + n, v = 5 + n, w = other + n + 2;
    center(m, 1, a, b, inverted);
    checkArm(m, 3, v, v + 1, ARMS[a]);
    checkArm(m, other, w, w + 1, ARMS[b]);
    String id = m.getIDCode();
    int[] map = m.getCanonizer().getGraphIndexes();
    var restored = new IDCodeParser().getCompactMolecule(id);
    restored.ensureHelperArrays(cHelperAll);
    assertEquals(id, restored.getIDCode());
    center(restored, map[1], a, b, inverted);
    checkArm(restored, map[3], map[v], map[v + 1], ARMS[a]);
    checkArm(restored, map[other], map[w], map[w + 1], ARMS[b]);
    return id;
  }

  @Test
  void priorityAndMirrorClasses() {
    for (int n : List.of(0, 1, 3, 7)) {
      String[][] ids = new String[8][8];
      var classes = new HashSet<String>();
      for (int a = 0; a < 8; a++)
        for (int b = 0; b < 8; b++) {
          ids[a][b] = verify(read("[C@]", a, b, n), a, b, n, false);
          assertTrue(classes.add(ids[a][b]));
        }
      for (int a = 0; a < 8; a++)
        for (int b = 0; b < 8; b++) {
          var opposite = read("[C@@]", a, b, n);
          assertEquals(ids[b][a], verify(opposite, a, b, n, true));
          // Reflection exchanges R and S (low bit) and reverses the center.
          assertEquals((a ^ b) == 1, ids[a][b].equals(ids[b ^ 1][a ^ 1]));
        }
    }
  }

  @Test
  void unspecifiedCenterAndIdenticalArms() {
    var classes = new HashSet<String>();
    for (int a = 0; a < 8; a++)
      for (int b = a; b < 8; b++) {
        var unknown = read("C", a, b, 1);
        assertEquals(a == b ? cAtomParityNone : cAtomParityUnknown, unknown.getAtomParity(1));
        assertEquals(cAtomCIPParityNone, unknown.getAtomCIPParity(1));
        String id = unknown.getIDCode();
        assertTrue(classes.add(id));
        assertEquals(id, read("C", b, a, 1).getIDCode());
        for (String marker : List.of("[C@]", "[C@@]"))
          assertEquals(a == b, id.equals(read(marker, a, b, 1).getIDCode()));
      }
    assertEquals(36, classes.size());
  }

  @Test
  void moveMassAcrossSitesAndRestore() {
    for (int a = 4; a < 8; a++)
      for (int b = 4; b < 8; b++) {
        if (a == b) continue;
        var m = read("[C@]", a, b, 3);
        String original = m.getIDCode();
        // Toggle one site per step, walking all four isotope combinations.
        for (int mask : new int[] {1, 3, 2, 0}) {
          int left = (mask & 1) == 0 ? a : a - 4;
          int right = (mask & 2) == 0 ? b : b - 4;
          m.setAtomMass(3, ARMS[left].mass);
          m.setAtomMass(11, ARMS[right].mass);
          m.ensureHelperArrays(cHelperAll);
          assertEquals(read("[C@]", left, right, 3).getIDCode(), verify(m, left, right, 3, false));
        }
        assertEquals(original, m.getIDCode());
      }
  }
}
