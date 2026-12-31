import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.HashMap;
import java.util.HashSet;
import org.junit.jupiter.api.Test;

class SpiroPriorityTest {
  private static final int R = cAtomCIPParityRorM, S = cAtomCIPParitySorP;

  // Ring A has two CH(F) sites next to the junction. Their priority order is
  // F, junction (O,C,C), outward CH2 (C,H,H), H. At either end @ therefore
  // gives R, including the closure digit before the terminal F.
  private static String arm(int label) {
    return label == R ? "[C@H]" : "[C@@H]";
  }

  private static String input(int a, int b, int left, int right, int marker, int order) {
    String closures = (order & 1) == 0 ? "12" : "21";
    String chain = "C".repeat(b - 2);
    String ether = (order & 2) == 0 ? "O" + chain : chain + "O";
    return "[C" + "@".repeat(marker) + "]" + closures + "(" + arm(left) + "(F)"
        + "C".repeat(a - 3) + arm(right) + "1F)" + ether + "2";
  }

  private static StereoMolecule read(String smiles) {
    var m = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES).parseMolecule(smiles);
    assertNotNull(m, smiles);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static int priority(boolean leftWins, int marker, int order) {
    // With closures 12 and O first in ring B the neighbours are right,
    // CH2, left, O. If the left site wins, priorities 3,4,2,1 are odd.
    boolean r = leftWins ^ (marker == 2) ^ (Integer.bitCount(order) == 1);
    return r ? R : S;
  }

  private static void check(StereoMolecule m, int center, int left, int right,
                            int x, int y, int label, int labelled, String smiles) {
    boolean distinct = x != y || labelled != -1;
    assertEquals(labelled == left ? 13 : 0, m.getAtomMass(left), smiles);
    assertEquals(labelled == right ? 13 : 0, m.getAtomMass(right), smiles);
    assertEquals(x, m.getAtomCIPParity(left), smiles);
    assertEquals(y, m.getAtomCIPParity(right), smiles);
    assertEquals(label, m.getAtomCIPParity(center), smiles);
    assertEquals(distinct, m.isAtomStereoCenter(center), smiles);
    assertEquals(distinct ? 3 : 2, m.getStereoCenterCount(), smiles);
    if (distinct) {
      assertFalse(m.isAtomParityPseudo(center), smiles);
      assertEquals(label == cAtomCIPParityNone, m.getAtomParity(center) == cAtomParityUnknown, smiles);
    } else {
      assertEquals(cAtomParityNone, m.getAtomParity(center), smiles);
    }
    if (label != cAtomCIPParityNone || !distinct) {
      boolean meso = x != y && labelled == -1;
      assertEquals(meso ? cChiralityMeso : cChiralityKnownEnantiomer,
          m.getChirality() & ~cChiralityIsomerCountMask, smiles);
    }
  }

  private static void roundTrip(StereoMolecule m, int a, int x, int y, int label, int labelled, String s) {
    int[] map = m.getCanonizer().getGraphIndexes();
    String id = m.getIDCode();
    var d = new IDCodeParser().getCompactMolecule(id);
    d.ensureHelperArrays(cHelperCIP);
    assertEquals(id, d.getIDCode(), s);
    check(d, map[0], map[1], map[a], x, y, label, labelled == -1 ? -1 : map[labelled], s);
  }

  @Test
  void spiroClasses() {
    var ids = new HashMap<String, String>();
    for (int a = 4; a <= 7; a++)
      for (int b = 4; b <= 7; b++)
        for (int x : new int[] {R, S})
          for (int y : new int[] {R, S})
            for (int marker = 0; marker <= 2; marker++)
              for (int order = 0; order < 4; order++) {
                String s = input(a, b, x, y, marker, order);
                var m = read(s);
                int label = x == y || marker == 0 ? cAtomCIPParityNone : priority(x == R, marker, order);
                assertEquals(label, m.getAtomCIPParity(0), s);
                check(m, 0, 1, a, x, y, label, -1, s);
                assertEquals(a + b + 1, m.getAtoms(), s);
                assertEquals(a + b + 2, m.getBonds(), s);
                assertEquals(a, m.getAtomRingSize(1), s);
                assertEquals(b, m.getAtomRingSize(a + 2), s);
                String id = m.getIDCode();
                String key = a + "/" + b + "/" + (x == y ? "same" + x : "opposite" + label);
                String previous = ids.putIfAbsent(key, id);
                if (previous != null) assertEquals(previous, id, s);
                roundTrip(m, a, x, y, label, -1, s);
              }
    // RR and SS are enantiomers. RS and SR each give the same two
    // meso configurations plus one unspecified state at the junction.
    assertEquals(80, ids.size());
    assertEquals(80, new HashSet<>(ids.values()).size());
  }

  @Test
  void isotopeBeforeHand() {
    for (int a = 4; a <= 7; a++)
      for (int x : new int[] {R, S})
        for (int marker = 1; marker <= 2; marker++)
          for (int order = 0; order < 4; order++) {
            int y = x == R ? S : R;
            String s = input(a, 5, x, y, marker, order);
            var m = read(s);
            String original = m.getIDCode();
            var ids = new HashSet<String>();
            for (int chosen : new int[] {1, a}) {
              m.setAtomMass(chosen, 13);
              m.ensureHelperArrays(cHelperAll);
              // Carbon-13 wins before comparing the descriptors of the two CH(F) sites.
              int label = priority(chosen == 1, marker, order);
              check(m, 0, 1, a, x, y, label, chosen, s);
              assertTrue(ids.add(m.getIDCode()), s);
              roundTrip(m, a, x, y, label, chosen, s);
              assertNotEquals(original, m.getIDCode(), s);
              m.setAtomMass(chosen, 0);
              m.ensureHelperArrays(cHelperCIP);
              check(m, 0, 1, a, x, y, priority(x == R, marker, order), -1, s);
              assertEquals(original, m.getIDCode(), s);
            }
          }
  }

  @Test
  void perpendicularRings() {
    // Synthetic 5,5 spiro system. The two pentagons are in the xy and yz planes.
    for (int left : new int[] {-1, 1})
      for (int right : new int[] {-1, 1})
        for (int ether : new int[] {-1, 1})
          for (boolean reverse : new boolean[] {false, true}) {
            int[][] xyz = {
              {0, 0, 0}, {-1240, 900, 0}, {-1980, 660, 1140 * left}, {-765, 2350, 0},
              {765, 2350, 0}, {1240, 900, 0}, {1980, 660, 1140 * right},
              {0, -835, -1150 * ether}, {0, -2213, -765 * ether},
              {0, -2260, 765 * ether}, {0, -900, 1240 * ether}
            };
            int[][] edges = {
              {0, 1}, {1, 2}, {1, 3}, {3, 4}, {4, 5}, {5, 6}, {5, 0},
              {0, 7}, {7, 8}, {8, 9}, {9, 10}, {10, 0}
            };
            var m = new StereoMolecule();
            int[] index = new int[xyz.length];
            for (int k = 0; k < xyz.length; k++) {
              int i = reverse ? xyz.length - 1 - k : k;
              index[i] = m.addAtom(i == 2 || i == 6 ? 9 : i == 7 ? 8 : 6);
              m.getAtomCoordinates(index[i])
                  .set(xyz[i][0] / 1000., xyz[i][1] / 1000., xyz[i][2] / 1000.);
            }
            for (int k = 0; k < edges.length; k++) {
              int[] e = edges[reverse ? edges.length - 1 - k : k];
              m.addBond(index[e[0]], index[e[1]], cBondTypeSingle);
            }
            m.ensureHelperArrays(cHelperCIP);
            // Determinants in Å³ are +2.53707 * left and -2.53707 * right
            // at CH(F), then +10.469072 * ether for O, left, right, CH2.
            int x = left > 0 ? S : R, y = right > 0 ? R : S;
            int label = x == y ? cAtomCIPParityNone : (left * ether > 0 ? R : S);
            String s = input(5, 5, x, y, ether > 0 ? 2 : 1, 0);
            check(m, index[0], index[1], index[5], x, y, label, -1, s);
            assertEquals(read(s).getIDCode(), m.getIDCode(), s);
          }
  }
}
