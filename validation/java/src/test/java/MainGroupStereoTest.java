import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.RXNFileParser;
import com.actelion.research.chem.reaction.Reaction;
import java.util.*;
import org.junit.jupiter.api.Test;

class MainGroupStereoTest {
  private static final boolean PIN = true;
  private static final int R = cAtomCIPParityRorM,
      S = cAtomCIPParitySorP,
      NONE = cAtomCIPParityNone;

  private static StereoMolecule parse(String text, int mode) {
    var p = new SmilesParser(mode);
    p.setRandomSeed(42);
    StereoMolecule m = p.parseMolecule(text);
    assertNotNull(m, text);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static StereoMolecule parse(String text) {
    return parse(text, 0);
  }

  private static void check(StereoMolecule m, int hand, String context) {
    m.ensureHelperArrays(cHelperCIP);
    int count = 0;
    for (int a = 0; a < m.getAtoms(); a++) {
      if (m.getAtomParity(a) == cAtomParityNone) continue;
      count++;
      assertEquals(hand, m.getAtomCIPParity(a), context);
    }
    assertEquals(hand == NONE ? 0 : 1, count, context);
  }

  private static int[] permutation(int n, int code) {
    List<Integer> left = new ArrayList<>(List.of(0, 1, 2, 3).subList(0, n));
    int[] p = new int[n];
    for (int i = 0; i < n; i++) {
      p[i] = left.remove(code % (n - i));
      code /= n - i;
    }
    return p;
  }

  // Priorities are supplied high to low. Methyl, ethyl, isopropyl and tert-butyl
  // differ in the number of carbon neighbours on their first carbon.
  private static void hands(String symbol, String charge, boolean large, String... ligands) {
    int n = ligands.length;
    Map<Integer, String> ids = new HashMap<>();
    Set<String> flat = new HashSet<>(), light = new HashSet<>();
    for (int i = 0; i < (n == 4 ? 24 : 6); i++) {
      int[] order = permutation(n, i);
      // At a root OCL places a lone pair first. Moving it to last takes three swaps.
      int swaps = n == 4 ? 0 : 3;
      StringBuilder tail = new StringBuilder();
      for (int j = 0; j < n; j++) {
        for (int k = 0; k < j; k++) if (order[k] > order[j]) swaps++;
        String arm = ligands[order[j]];
        tail.append(j == n - 1 ? arm : "(" + arm + ")");
      }
      for (int flip = 0; flip < 2; flip++) {
        String input = "[" + symbol + (flip == 0 ? "@" : "@@") + charge + "]" + tail;
        int hand = (swaps + flip) % 2 == 0 ? S : R;
        var m = parse(input);
        check(m, hand, input);
        String id = m.getIDCode();
        ids.putIfAbsent(hand, id);
        assertEquals(ids.get(hand), id, input);
        flat.add(new Canonizer(m, Canonizer.NEGLECT_ANY_STEREO_INFORMATION).getIDCode());
        light.add(new Canonizer(m, Canonizer.NEGLECT_LARGE_ATOM_STEREO_INFORMATION).getIDCode());
        var restored = new IDCodeParser().getCompactMolecule(id);
        check(restored, hand, input);
        assertEquals(id, restored.getIDCode(), input);
        assertEquals(id, parse(new IsomericSmilesCreator(m).getSmiles()).getIDCode(), input);
      }
    }
    assertNotEquals(ids.get(R), ids.get(S));
    assertEquals(1, flat.size());
    assertEquals(large ? flat : new HashSet<>(ids.values()), light);
  }

  @Test
  void fourHeavyLigands() {
    hands("C", "", false, "I", "Br", "Cl", "F");
    hands("B", "-", false, "I", "Br", "Cl", "F");
    hands("Si", "", true, "I", "Br", "Cl", "F");
    hands("N", "+", false, "C(C)(C)C", "C(C)C", "CC", "C");
    hands("P", "+", true, "C(C)(C)C", "C(C)C", "CC", "C");
    hands("P", "", true, "F", "=O", "N", "C");
    hands("S", "", true, "=O", "=N", "CC", "C");
  }

  @Test
  void lonePairConvention() {
    hands("P", "", true, "C(C)C", "CC", "C");
    hands("S", "+", true, "C(C)C", "CC", "C");
    hands("S", "", true, "=O", "CC", "C");
    // A non-root centre is reached from the methyl group.
    check(parse("C[P@](CC)C(C)C"), R, "phosphine");
    check(parse("C[S@+](CC)C(C)C"), R, "sulfonium");
    check(parse("C[S@](=O)CC"), S, "sulfoxide");
  }

  @Test
  void ineligibleCentres() {
    for (String s :
        List.of(
            "FB(Cl)Br",
            "F[B-](Cl)Br.[Na+]",
            "F[BH-](F)Br.[Na+]",
            "CN(CC)C(C)C",
            "C[P+](C)(CC)C(C)C",
            "CS(=O)C")) {
      check(parse(s), NONE, s);
    }
  }

  private static String borate(String h, int hand) {
    return "F[B"
        + (hand == R ? "@" : "@@")
        + (h.isEmpty() ? "H-]" : "-](" + h + ")")
        + "(Cl)Br.[Na+]";
  }

  @Test
  void explicitIsotopes() throws Exception {
    Set<String> ids = new HashSet<>();
    for (int hand : new int[] {R, S})
      for (int mass : new int[] {2, 3}) {
        String s = borate("[" + mass + "H]", hand);
        var m = parse(s);
        check(m, hand, s);
        m.validate();
        assertTrue(ids.add(m.getIDCode()));
        var restored = new IDCodeParser().getCompactMolecule(m.getIDCode());
        check(restored, hand, s);
        assertEquals(m.getIDCode(), restored.getIDCode());
      }
  }

  @Test
  void implicitHydride() {
    Set<String> ids = new HashSet<>();
    for (int hand : new int[] {R, S}) {
      String text = borate("", hand);
      var m = parse(text);
      assertEquals(1, m.getImplicitHydrogens(1));
      assertEquals(-1, m.getAtomCharge(1));
      check(m, PIN ? NONE : hand, text);
      ids.add(m.getIDCode());
      assertEquals(m.getIDCode(), parse(borate("[H]", hand)).getIDCode());
      var explicit = parse(text, SmilesParser.MODE_MAKE_HYDROGEN_EXPLICIT);
      assertEquals(4, explicit.getAllConnAtoms(1));
      check(explicit, hand, text);
      assertEquals(!PIN, m.getIDCode().equals(explicit.getIDCode()));
    }
    assertEquals(PIN ? 1 : 2, ids.size());
  }

  @Test
  void hydrideDecoding() {
    Set<String> ids = new HashSet<>();
    for (int hand : new int[] {R, S}) {
      String s = borate("[H]", hand);
      var m = parse(s, SmilesParser.MODE_MAKE_HYDROGEN_EXPLICIT);
      String id = m.getIDCode();
      assertTrue(ids.add(id));
      var restored = new IDCodeParser().getCompactMolecule(id);
      check(restored, PIN ? NONE : hand, s);
      assertEquals(!PIN, id.equals(restored.getIDCode()));
    }
  }

  // The vectors in Br, Cl, F, H order form a regular tetrahedron. Subtracting
  // H from the first three gives determinant +16 (S). Reflecting z gives R.
  private static final int[][] V = {{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}};

  private static String table(int code, int z) {
    String[] labels = {"Br", "Cl", "F"};
    StringBuilder out =
        new StringBuilder(
            "M  V30 BEGIN CTAB\n"
                + "M  V30 COUNTS 4 3 0 0 1\n"
                + "M  V30 BEGIN ATOM\n"
                + "M  V30 1 B 0 0 0 11 CHG=-1\n");
    int[] p = permutation(3, code);
    for (int i = 0; i < 3; i++) {
      int k = p[i];
      out.append(
          "M  V30 "
              + (i + 2)
              + " "
              + labels[k]
              + " "
              + V[k][0]
              + " "
              + V[k][1]
              + " "
              + (z * V[k][2])
              + " "
              + (12 + k)
              + "\n");
    }
    out.append("M  V30 END ATOM\nM  V30 BEGIN BOND\n");
    for (int i = 0; i < 3; i++)
      out.append("M  V30 " + (i + 1) + " 1 1 " + (code % 2 == 0 ? i + 2 : 4 - i) + "\n");
    return out + "M  V30 END BOND\nM  V30 END CTAB\n";
  }

  @Test
  void mappedBoronGeometry() throws Exception {
    Set<String> ids = new HashSet<>();
    for (int code = 0; code < 6; code++) {
      String text =
          "$RXN V3000\nborate\n  OCL-RS\n3D\nM  V30 COUNTS 1 1\nM  V30 BEGIN REACTANT\n"
              + table(code, 1)
              + "M  V30 END REACTANT\nM  V30 BEGIN PRODUCT\n"
              + table(5 - code, -1)
              + "M  V30 END PRODUCT\nM  END\n";
      var r = new Reaction();
      assertTrue(new RXNFileParser().parse(r, text, true));
      for (int side = 0; side < 2; side++) {
        var m = r.getMolecule(side);
        int expected = side == 0 ? S : R;
        check(m, PIN ? NONE : expected, text);
        assertEquals(4, m.getAllAtoms());
        assertEquals(3, m.getAllBonds());
        for (int a = 0; a < 4; a++) {
          int map = m.getAtomMapNo(a);
          assertEquals(List.of(5, 35, 17, 9).get(map - 11), m.getAtomicNo(a));
          if (map == 11) {
            assertEquals(-1, m.getAtomCharge(a));
            assertEquals(1, m.getImplicitHydrogens(a));
          } else {
            // Molfile import reverses both y and z.
            assertEquals(V[map - 12][0], Math.signum(m.getAtomX(a)));
            assertEquals(-V[map - 12][1], Math.signum(m.getAtomY(a)));
            assertEquals((side == 0 ? -1 : 1) * V[map - 12][2], Math.signum(m.getAtomZ(a)));
          }
        }
        ids.add(m.getIDCode());
      }
    }
    assertEquals(PIN ? 1 : 2, ids.size());
  }

  @Test
  void chargeAndQueryState() {
    var m = new StereoMolecule();
    m.addAtom(5);
    for (int i = 0; i < 3; i++) {
      int atom = m.addAtom(new int[] {35, 17, 9}[i]);
      m.setAtomX(atom, V[i][0]);
      m.setAtomY(atom, V[i][1]);
      m.setAtomZ(atom, V[i][2]);
      m.addBond(0, atom, cBondTypeSingle);
    }
    check(m, NONE, "neutral");
    String neutral = m.getIDCode();
    m.setAtomCharge(0, -1);
    assertEquals(1, m.getImplicitHydrogens(0));
    check(m, PIN ? NONE : S, "charged");
    String charged = m.getIDCode();
    int parity = m.getAtomParity(0);
    assertNotEquals(neutral, charged);
    m.setFragment(true);
    check(m, NONE, "open query");
    assertEquals(0, m.getImplicitHydrogens(0));
    m.setAtomQueryFeature(0, cAtomQFNoMoreNeighbours, true);
    assertEquals(1, m.getImplicitHydrogens(0));
    // Fragment ranking retains atom parity but deliberately skips CIP assignment.
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(parity, m.getAtomParity(0));
    assertEquals(NONE, m.getAtomCIPParity(0));
    m.setFragment(false);
    assertEquals(charged, m.getIDCode());
    m.setAtomCharge(0, 0);
    check(m, NONE, "neutral again");
    assertEquals(neutral, m.getIDCode());
  }

  @Test
  void hydrogenatedPeers() {
    for (String text :
        List.of("F[C@H](Cl)Br", "F[Si@H](Cl)Br", "C[N@H+](CC)C(C)C.[Cl-]", "F[P@H+](Cl)Br.[Cl-]")) {
      check(parse(text), R, text);
      check(parse(text.replace("@", "@@")), S, text);
    }
  }

  @Test
  void isotopeAndAlkylTransfer() {
    Set<String> seen = new HashSet<>();
    for (String start :
        List.of(
            "C[B@H-](CC)C(C)C.[Na+]",
            "F[10B@H-](Cl)Br.[Na+]",
            "[2H][B@H-](Cl)Br.[Na+]",
            "[2H][B@H-]([3H])Br.[Na+]")) {
      for (int hand : new int[] {R, S}) {
        String text = hand == R ? start : start.replace("@", "@@");
        var m = parse(text);
        check(m, PIN ? NONE : hand, text);
        assertEquals(hand == R || !PIN, seen.add(m.getIDCode()));
        for (String table :
            List.of(new MolfileCreator(m).getMolfile(), new MolfileV3Creator(m).getMolfile())) {
          var copy = new MolfileParser().getCompactMolecule(table);
          check(copy, PIN ? NONE : hand, text);
          assertEquals(m.getIDCode(), copy.getIDCode(), text);
        }
      }
    }
  }

  @Test
  void unspecifiedHydride() {
    String text = "F[BH-](Cl)Br.[Na+]";
    var m = parse(text);
    assertEquals(PIN ? cAtomParityNone : cAtomParityUnknown, m.getAtomParity(1));
    assertEquals(parse(text, SmilesParser.MODE_MAKE_HYDROGEN_EXPLICIT).getIDCode(), m.getIDCode());
    assertEquals(PIN, m.getIDCode().equals(parse(borate("", R)).getIDCode()));
    assertEquals(PIN, m.getIDCode().equals(parse(borate("", S)).getIDCode()));
  }

  @Test
  void boratePrioritySweep() {
    // A non-root @ centre sees a,H,b,c. The H moves to last with two swaps.
    String[] ligands = {"I", "Br", "Cl", "F", "O", "N", "C", "[3H]", "[2H]"};
    Set<String> implicitIds = new HashSet<>(), explicitIds = new HashSet<>();
    int count = 0;
    for (int a = 0; a < ligands.length; a++) {
      for (int b = 0; b < ligands.length; b++) {
        if (a == b) continue;
        for (int c = 0; c < ligands.length; c++) {
          if (c == a || c == b) continue;
          int swaps = (a > b ? 1 : 0) + (a > c ? 1 : 0) + (b > c ? 1 : 0);
          for (int flip = 0; flip < 2; flip++) {
            String text =
                ligands[a]
                    + "[B"
                    + (flip == 0 ? "@" : "@@")
                    + "H-]("
                    + ligands[b]
                    + ")"
                    + ligands[c]
                    + ".[Na+]";
            int hand = (swaps + flip) % 2 == 0 ? S : R;
            var explicit = parse(text, SmilesParser.MODE_MAKE_HYDROGEN_EXPLICIT);
            var implicit = parse(text);
            // Explicit H is moved to the last index. Atom parity therefore
            // follows the input marker even when the CIP label changes.
            assertEquals(flip == 0 ? cAtomParity2 : cAtomParity1, explicit.getAtomParity(1), text);
            check(implicit, PIN ? NONE : hand, text);
            assertEquals(!PIN, implicit.getIDCode().equals(explicit.getIDCode()), text);
            explicitIds.add(explicit.getIDCode());
            implicitIds.add(implicit.getIDCode());
            count++;
          }
        }
      }
    }
    assertEquals(1008, count);
    assertEquals(168, explicitIds.size());
    assertEquals(PIN ? 84 : 168, implicitIds.size());
  }
}
