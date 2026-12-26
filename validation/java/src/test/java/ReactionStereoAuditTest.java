import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.io.RXNFileCreator;
import com.actelion.research.chem.io.RXNFileParser;
import com.actelion.research.chem.io.RXNFileV3Creator;
import com.actelion.research.chem.reaction.Reaction;
import java.util.*;
import org.junit.jupiter.api.Test;

class ReactionStereoAuditTest {
  // Two carbon centres followed by the higher, then lower, priority halogen on each.
  private static final String[] ELEMENT = {"C", "C", "Cl", "F", "I", "Br"};
  private static final int[] Z = {6, 6, 17, 9, 53, 35};
  private static final int[] MAP = {19, 3, 11, 7, 13, 5};
  private static final int[] X = {-1, 1, -2, -2, 2, 2};
  private static final int[] Y = {0, 0, 1, -1, 1, -1};
  private static final int[][] EDGE = {{0,1}, {0,2}, {0,3}, {1,4}, {1,5}};

  private static int[] permutation(int code) {
    var pool = new ArrayList<>(List.of(0, 1, 2, 3, 4, 5));
    int[] order = new int[6];
    for (int i = 0; i < 6; i++) {
      order[i] = pool.remove(code % (6 - i));
      code /= 6 - i;
    }
    return order;
  }

  private static String three(int n) {
    return (n < 10 ? "  " : " ") + n;
  }

  private static String coordinate(int n) {
    String s = n + ".0000";
    return " ".repeat(10 - s.length()) + s;
  }

  // Signed wedges point outwards from each tetrahedral carbon. In the alkene
  // participant, reflection of one halogen pair exchanges E and Z.
  private static String table(boolean v3, int order, int flips, boolean alkene, String group) {
    StringBuilder out = new StringBuilder(v3
        ? "M  V30 BEGIN CTAB\nM  V30 COUNTS 6 5 0 0 0\nM  V30 BEGIN ATOM\n"
        : "$MOL\nsynthetic\n  OCL-RS\n\n  6  5  0  0  1  0  0  0  0  0999 V2000\n");
    int[] index = new int[6];
    int pos = 0;
    for (int i : permutation(order)) {
      int id = ++pos;
      index[i] = id;
      int x = X[i] + (alkene ? 7 : 0);
      int y = alkene && i >= 4 && (flips & 4) != 0 ? -Y[i] : Y[i];
      int map = MAP[i] + (alkene ? 40 : 0);
      if (v3) {
        out.append("M  V30 " + id + " " + ELEMENT[i] + " " + x + " " + y + " 0 " + map + "\n");
      } else {
        out.append(coordinate(x) + coordinate(y) + coordinate(0) + " " + ELEMENT[i]
            + " ".repeat(3 - ELEMENT[i].length()) + " 0  0  0  0  0  0  0  0  0" + three(map) + "  0  0\n");
      }
    }
    if (v3) out.append("M  V30 END ATOM\nM  V30 BEGIN BOND\n");
    for (int j = 0; j < 5; j++) {
      int e = (order & 1) == 0 ? j : 4 - j;
      int a = EDGE[e][0], b = EDGE[e][1];
      int type = alkene && e == 0 ? 2 : 1;
      int cfg = alkene || (e != 1 && e != 3) ? 0 : (flips & (1 << a)) == 0 ? 1 : 3;
      if (v3) {
        out.append("M  V30 " + (j + 1) + " " + type + " " + index[a] + " " + index[b]
            + (cfg == 0 ? "" : " CFG=" + cfg) + "\n");
      } else {
        out.append(three(index[a]) + three(index[b]) + three(type) + three(cfg == 3 ? 6 : cfg)
            + "  0  0  0\n");
      }
    }
    if (!v3) return out + "M  END\n";
    out.append("M  V30 END BOND\n");
    if (!alkene) out.append("M  V30 BEGIN COLLECTION\nM  V30 MDLV30/" + group
        + " ATOMS=(2 " + index[0] + " " + index[1] + ")\nM  V30 END COLLECTION\n");
    return out + "M  V30 END CTAB\n";
  }

  private static String record(boolean v3, int order, int before, int after, String group) {
    String header = (v3 ? "$RXN V3000" : "$RXN") + "\nstereo\n  OCL-RS\nno shortcut\n";
    return header + (v3 ? "M  V30 COUNTS 2 2\nM  V30 BEGIN REACTANT\n" : "  2  2\n")
        + table(v3, order, before, false, group) + table(v3, 719 - order, before, true, group)
        + (v3 ? "M  V30 END REACTANT\nM  V30 BEGIN PRODUCT\n" : "")
        + table(v3, order, after, true, group) + table(v3, 719 - order, after, false, group)
        + (v3 ? "M  V30 END PRODUCT\nM  END\n" : "");
  }

  private static Reaction read(String text, boolean ignoreCode) throws Exception {
    var r = new Reaction();
    assertTrue(new RXNFileParser().parse(r, text, ignoreCode));
    assertEquals(2, r.getReactants());
    assertEquals(2, r.getProducts());
    return r;
  }

  private static int[] graph(StereoMolecule m, boolean alkene) {
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(6, m.getAllAtoms());
    assertEquals(5, m.getAllBonds());
    int[] ix = new int[6];
    Arrays.fill(ix, -1);
    for (int a = 0; a < 6; a++) {
      int map = m.getAtomMapNo(a) - (alkene ? 40 : 0);
      for (int i = 0; i < 6; i++) if (MAP[i] == map) ix[i] = a;
    }
    for (int i = 0; i < 6; i++) {
      assertTrue(ix[i] >= 0);
      assertEquals(Z[i], m.getAtomicNo(ix[i]));
      assertEquals(!alkene && i < 2 ? 1 : 0, m.getImplicitHydrogens(ix[i]));
      assertEquals(0, m.getAtomCharge(ix[i]));
    }
    for (int[] edge : EDGE) {
      int b = m.getBond(ix[edge[0]], ix[edge[1]]);
      assertTrue(b >= 0);
      assertEquals(alkene && edge[1] == 1 ? 2 : 1, m.getBondOrder(b));
    }
    return ix;
  }

  private static void tetra(StereoMolecule m, int flips, int type) {
    int[] ix = graph(m, false);
    boolean[] s = {(flips & 1) == 0, (flips & 2) != 0};
    for (int i = 0; i < 2; i++) {
      int center = ix[i];
      int a = ix[2 + 2*i], b = ix[3 + 2*i], c = ix[1-i];
      boolean odd = (a > b) ^ (a > c) ^ (b > c);
      assertEquals((s[i] ^ odd) ? cAtomParity2 : cAtomParity1, m.getAtomParity(center));
      assertEquals(s[i] ? cAtomCIPParitySorP : cAtomCIPParityRorM, m.getAtomCIPParity(center));
      assertEquals(type, m.getAtomESRType(center));
    }
    if (type != cESRTypeAbs)
      assertEquals(m.getAtomESRGroup(ix[0]), m.getAtomESRGroup(ix[1]));
  }

  private static void alkene(StereoMolecule m, int flips) {
    int[] ix = graph(m, true);
    int bond = m.getBond(ix[0], ix[1]);
    boolean e = (flips & 4) != 0;
    boolean reverse = (ix[2] > ix[3]) ^ (ix[4] > ix[5]);
    assertEquals((e ^ reverse) ? cBondParityEor1 : cBondParityZor2, m.getBondParity(bond));
    assertEquals(e ? cBondCIPParityEorP : cBondCIPParityZorM, m.getBondCIPParity(bond));
  }

  private static void check(Reaction r, int before, int after, int type) {
    for (boolean product : new boolean[]{false, true}) {
      var first = product ? r.getProduct(0) : r.getReactant(0);
      var second = product ? r.getProduct(1) : r.getReactant(1);
      boolean reverse = first.getAtomMapNo(0) > 40;
      tetra(reverse ? second : first, product ? after : before, type);
      alkene(reverse ? first : second, product ? after : before);
    }
  }

  @Test void fullPermutationPanel() throws Exception {
    for (boolean v3 : new boolean[]{false, true}) {
      for (int order = 0; order < 720; order++) {
        for (int before = 0; before < 8; before++) {
          int after = (before + order) % 8;
          check(read(record(v3, order, before, after, "STEABS"), true), before, after, cESRTypeAbs);
        }
      }
    }
  }

  @Test void enhancedGroups() throws Exception {
    for (int type : new int[]{cESRTypeAnd, cESRTypeOr}) {
      String group = type == cESRTypeAnd ? "STERAC1" : "STEREL1";
      for (int order = 0; order < 720; order += 29) {
        for (int before = 0; before < 4; before++) {
          var r = read(record(true, order, before, before ^ 5, group), true);
          check(r, before, before ^ 5, type);
          String text = new RXNFileV3Creator(r).getRXNfile();
          check(read(text, true), before, before ^ 5, type);
        }
      }
    }
  }

  @Test void externalRoundTrips() throws Exception {
    for (boolean from : new boolean[]{false, true}) {
      for (int before = 0; before < 8; before++) {
        for (int after = 0; after < 8; after++) {
          var r = read(record(from, 13 * before + 29 * after, before, after, "STEABS"), true);
          for (boolean to : new boolean[]{false, true}) {
            String text = to ? new RXNFileV3Creator(r).getRXNfile() : new RXNFileCreator(r).getRXNfile();
            check(r, before, after, cESRTypeAbs);
            check(read(text, true), before, after, cESRTypeAbs);
            check(read(text, false), before, after, cESRTypeAbs);
          }
        }
      }
    }
  }

  @Test void deliberateChanges() throws Exception {
    for (boolean v3 : new boolean[]{false, true}) {
      String raw = record(v3, 0, 0, 0, "STEABS");
      String wedge = v3 ? "M  V30 2 1 1 3 CFG=1" : "  1  3  1  1  0  0  0";
      String dash = v3 ? "M  V30 2 1 1 3 CFG=3" : "  1  3  1  6  0  0  0";
      var changed = read(raw.replaceFirst(wedge, dash), true);
      assertThrows(AssertionError.class, () -> check(changed, 0, 0, cESRTypeAbs));
      check(changed, 1, 0, cESRTypeAbs);
      var reversed = read(record(v3, 719, 0, 4, "STEABS"), true);
      assertThrows(AssertionError.class, () -> check(reversed, 0, 0, cESRTypeAbs));
      check(reversed, 0, 4, cESRTypeAbs);
    }
  }

  @Test void crossedDoubleBond() throws Exception {
    for (boolean v3 : new boolean[]{false, true}) {
      String known = v3 ? "M  V30 1 2 1 2" : "  1  2  2  0  0  0  0";
      String crossed = v3 ? known + " CFG=2" : "  1  2  2  3  0  0  0";
      for (int flips : new int[]{0, 4}) {
        String text = record(v3, 0, flips, flips, "STEABS").replaceFirst(known, crossed);
        var r = read(text, true);
        for (String output : new String[]{text, new RXNFileCreator(r).getRXNfile(),
            new RXNFileV3Creator(r).getRXNfile()}) {
          var copy = read(output, true);
          var m = copy.getProduct(0);
          int[] ix = graph(m, true);
          int b = m.getBond(ix[0], ix[1]);
          assertEquals(cBondTypeCross, m.getBondType(b));
          assertEquals(cBondParityUnknown, m.getBondParity(b));
          alkene(copy.getReactant(1), flips);
        }
      }
    }
  }
}
