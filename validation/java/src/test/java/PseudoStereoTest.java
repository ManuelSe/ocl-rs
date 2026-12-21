import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class PseudoStereoTest {
  private static final int R = cAtomCIPParityRorM, S = cAtomCIPParitySorP;
  private static final int E = cBondCIPParityEorP, Z = cBondCIPParityZorM;

  private static StereoMolecule read(String smiles) {
    var m = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES).parseMolecule(smiles);
    assertNotNull(m, smiles);
    m.ensureHelperArrays(cHelperCIP);
    assertFalse(m.isFragment());
    return m;
  }

  private static void chirality(StereoMolecule m, int expected) {
    assertEquals(expected, m.getChirality() & ~cChiralityIsomerCountMask);
  }

  private static StereoMolecule decode(StereoMolecule m) {
    String id = m.getIDCode();
    var d = new IDCodeParser().getCompactMolecule(id);
    d.ensureHelperArrays(cHelperCIP);
    assertEquals(id, d.getIDCode());
    return d;
  }

  private static String arm(int length, int label) {
    // F > inward carbon > methyl > H. The incoming bond is listed before F.
    return "C".repeat(length) + (label == R ? "[C@H](F)C" : "[C@@H](F)C");
  }

  private static void checkCenter(StereoMolecule m, int center, int label) {
    chirality(m, cChiralityMeso);
    assertEquals(3, m.getStereoCenterCount());
    assertTrue(m.isAtomStereoCenter(center));
    assertFalse(m.isAtomParityPseudo(center));
    assertEquals(label, m.getAtomCIPParity(center));
    assertFalse(m.getCanonizer().hasCIPParityDistinctionProblem());
  }

  @Test
  void remoteEnantiomorphicLigands() {
    for (int n : List.of(0, 1, 3, 8)) {
      String[] ligand = {"Br", "Cl", arm(n, R), arm(n, S)};
      String[] id = new String[3];
      int count = 0;
      for (int a = 0; a < 4; a++)
        for (int b = 0; b < 4; b++)
          for (int c = 0; c < 4; c++)
            for (int d = 0; d < 4; d++) {
              int[] order = {a, b, c, d};
              if (Arrays.stream(order).distinct().count() != 4) continue;
              int swaps = 0;
              for (int i = 0; i < 4; i++)
                for (int j = 0; j < i; j++) if (order[j] > order[i]) swaps++;
              for (int reverse = 0; reverse < 2; reverse++) {
                String smiles = reverse == 0 ? "[C@]" : "[C@@]";
                for (int i = 0; i < 3; i++) smiles += "(" + ligand[order[i]] + ")";
                var m = read(smiles + ligand[d]);
                int expected = (swaps + reverse) % 2 == 0 ? S : R;
                checkCenter(m, 0, expected);
                int next = 1;
                for (int k : order) {
                  if (k >= 2) assertEquals(k == 2 ? R : S, m.getAtomCIPParity(next + n));
                  next += k < 2 ? 1 : n + 3;
                }
                assertEquals(next, m.getAtoms());
                if (id[expected] == null) id[expected] = m.getIDCode();
                assertEquals(id[expected], m.getIDCode());
                checkCenter(decode(m), m.getCanonizer().getGraphIndexes()[0], expected);
                count++;
              }
            }
      assertEquals(48, count);
      assertNotEquals(id[R], id[S]);
      var unknown = read("C(Br)(Cl)(" + ligand[2] + ")" + ligand[3]);
      assertEquals(cAtomParityUnknown, unknown.getAtomParity(0));
      assertEquals(cAtomCIPParityNone, unknown.getAtomCIPParity(0));
      assertNotEquals(id[R], unknown.getIDCode());
      assertNotEquals(id[S], unknown.getIDCode());
    }
  }

  @Test
  void isotopeBreaksMirrorSymmetry() {
    for (int n : List.of(0, 1, 3, 8)) {
      var m = read("[C@](Br)(Cl)(" + arm(n, R) + ")" + arm(n, S));
      int siteR = 3 + n, siteS = 6 + 2 * n;
      String original = m.getIDCode();
      Set<String> labelled = new HashSet<>();
      for (int site : new int[] {siteR, siteS}) {
        assertEquals(1, m.getImplicitHydrogens(site));
        m.setAtomMass(site, 13);
        m.ensureHelperArrays(cHelperAll);
        assertEquals(R, m.getAtomCIPParity(siteR));
        assertEquals(S, m.getAtomCIPParity(siteS));
        assertEquals(site == siteR ? S : R, m.getAtomCIPParity(0));
        chirality(m, cChiralityKnownEnantiomer);
        assertTrue(labelled.add(m.getIDCode()));
        assertNotEquals(original, m.getIDCode());
        var restored = decode(m);
        int[] map = m.getCanonizer().getGraphIndexes();
        assertEquals(13, restored.getAtomMass(map[site]));
        assertEquals(site == siteR ? S : R, restored.getAtomCIPParity(map[0]));
        m.setAtomMass(site, 0);
        m.ensureHelperArrays(cHelperCIP);
        checkCenter(m, 0, S);
        assertEquals(original, m.getIDCode());
      }
    }
  }

  @Test
  void terminalMethylPriority() {
    // cip-001. The pin promotes a labelled methyl above the inward carbon.
    // Rule 1a requires the inward carbon to win for both arms, giving R and S.
    int labelledR = S, labelledS = R;
    for (int n : List.of(0, 1, 3, 8)) {
      var m = read("[C@](Br)(Cl)(" + arm(n, R) + ")" + arm(n, S));
      int siteR = 3 + n, siteS = 6 + 2 * n;
      for (int site : new int[] {siteR, siteS}) {
        assertEquals(3, m.getImplicitHydrogens(site + 2));
        m.setAtomMass(site + 2, 13);
        m.ensureHelperArrays(cHelperCIP);
        assertEquals(site == siteR ? labelledR : R, m.getAtomCIPParity(siteR));
        assertEquals(site == siteS ? labelledS : S, m.getAtomCIPParity(siteS));
        assertEquals(site == siteR ? S : R, m.getAtomCIPParity(0));
        m.setAtomMass(site + 2, 0);
        m.ensureHelperArrays(cHelperCIP);
        checkCenter(m, 0, S);
        assertEquals(R, m.getAtomCIPParity(siteR));
        assertEquals(S, m.getAtomCIPParity(siteS));
      }
    }
  }

  @Test
  void alkeneWithEnantiomorphicLigands() {
    for (int n : List.of(0, 1, 3, 8)) {
      var ids = new HashMap<String, String>();
      for (int a : List.of(R, S))
        for (int b : List.of(R, S))
          for (String slash : List.of("/", "\\")) {
            var m = read("Br/C(Cl)=C(" + slash + arm(n, a) + ")" + arm(n, b));
            assertEquals(a, m.getAtomCIPParity(4 + n));
            assertEquals(b, m.getAtomCIPParity(7 + 2 * n));
            assertEquals(2, m.getStereoCenterCount());
            chirality(m, cChiralityKnownEnantiomer);
            int bond = m.getBond(1, 3);
            boolean opposite = slash.equals("/") == (a == R);
            int label = a == b ? cBondCIPParityNone : opposite ? E : Z;
            assertEquals(label, m.getBondCIPParity(bond));
            assertEquals(a == b, m.getBondParity(bond) == cBondParityNone);
            assertFalse(m.isBondParityPseudo(bond));
            String key = a == b ? "same" + a : "opposite" + label;
            assertEquals(ids.computeIfAbsent(key, k -> m.getIDCode()), m.getIDCode());
            var restored = decode(m);
            int[] map = m.getCanonizer().getGraphIndexes();
            assertEquals(label, restored.getBondCIPParity(restored.getBond(map[1], map[3])));
          }
      assertEquals(4, new HashSet<>(ids.values()).size());
    }
  }

  private static String chain(int n, int word) {
    String s = "";
    for (int i = 0; i < n; i++)
      s += ((word >> i & 1) == 0 ? "[C@H]" : "[C@@H]") + (i % 2 == 0 ? "(F)" : "(I)");
    return s + "C";
  }

  @Test
  void pairedChains() {
    // (a,b,@) and (b,a,@@) both map to the ordered pair (a,b).
    for (int n = 1; n <= 4; n++) {
      int size = 1 << n;
      String[][] ids = new String[size][size];
      var classes = new HashSet<String>();
      int meso = 0;
      for (int a = 0; a < size; a++)
        for (int b = 0; b < size; b++) {
          var m = read("Br[C@](Cl)(" + chain(n, a) + ")" + chain(n, b));
          boolean mirror = (a ^ b) == size - 1;
          if (mirror) meso++;
          chirality(m, mirror ? cChiralityMeso : cChiralityKnownEnantiomer);
          assertEquals(2 * n + (a == b ? 0 : 1), m.getStereoCenterCount());
          assertEquals(a != b, m.isAtomStereoCenter(1));
          assertEquals(a == b, m.getAtomParity(1) == cAtomParityNone);
          ids[a][b] = m.getIDCode();
          assertTrue(classes.add(ids[a][b]), n + " " + a + " " + b);
        }
      assertEquals(size, meso);
      for (int a = 0; a < size; a++)
        for (int b = 0; b < size; b++) {
          var reverse = read("Br[C@@](Cl)(" + chain(n, a) + ")" + chain(n, b));
          assertEquals(ids[b][a], reverse.getIDCode());
          assertEquals(a == b, ids[a][b].equals(reverse.getIDCode()));
          assertEquals((a ^ b) == size - 1, ids[a][b].equals(ids[size - 1 - b][size - 1 - a]));
        }
    }
  }
}
