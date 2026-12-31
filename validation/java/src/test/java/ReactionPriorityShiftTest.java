import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.io.*;
import com.actelion.research.chem.reaction.*;
import java.util.Arrays;
import org.junit.jupiter.api.Test;

/** Separate geometry at the mapped site from its priority-dependent descriptor. */
class ReactionPriorityShiftTest {
  // Atom 0 carries the two arms 1-2 (C-O or C=O) and 3-4-5 (C-O-C).
  // Atom 6 is the wedge F or the far alkene carbon bonded to F7 and Cl8.
  private static final int[] MAP = {7, 53, 2, 61, 37, 91, 29, 17, 13};
  private static final int[][] EDGE = {
    {0, 1}, {1, 2}, {0, 3}, {3, 4}, {4, 5}, {0, 6}, {6, 7}, {6, 8}
  };
  private static final int[][] TETRA = {
    {0, 0}, {-2, -1}, {-3, 0}, {2, -1}, {3, 0}, {5, -1}, {0, 2}
  };
  private static final int[][] ALKENE = {
    {0, 0}, {-1, 2}, {-3, 2}, {-1, -2}, {-3, -2}, {-4, -4}, {2, 0}, {3, -2}, {3, 2}
  };
  private static final String[] ELEMENT = {"C", "C", "O", "C", "O", "C", "C", "F", "Cl"};
  private static final int[] Z = {6, 6, 8, 6, 8, 6, 6, 9, 17};

  private static String field(int n, int width) {
    String s = Integer.toString(n);
    return " ".repeat(width - s.length()) + s;
  }

  private record Side(boolean alkene, boolean oxidized, boolean invert, boolean swap, boolean complement) {
    int map(int i) {
      return complement ? 1000 - MAP[i] : MAP[i];
    }

    String table(boolean v3) {
      int[][] xy = alkene ? ALKENE : TETRA;
      int n = xy.length;
      int[] index = new int[n];
      StringBuilder out = new StringBuilder(v3
          ? "M  V30 BEGIN CTAB\nM  V30 COUNTS " + n + " " + (n - 1) + " 0 0 1\nM  V30 BEGIN ATOM\n"
          : "$MOL\npriority\n  OCL-RS\n\n  " + n + "  " + (n - 1) + "  0  0  1  0  0  0  0  0999 V2000\n");
      for (int row = 0; row < n; row++) {
        int i = swap && (row == 1 || row == 3) ? 4 - row : row;
        int x = xy[i][0], y = alkene && invert && i >= 7 ? -xy[i][1] : xy[i][1];
        String el = !alkene && i == 6 ? "F" : ELEMENT[i];
        int id = index[i] = row + 1;
        if (v3) {
          out.append("M  V30 " + id + " " + el + " " + x + " " + y + " 0 " + map(i) + "\n");
        } else {
          out.append(field(x, 5) + ".0000" + field(y, 5) + ".0000    0.0000 "
              + el + " ".repeat(3 - el.length()) + " 0" + "  0".repeat(8) + field(map(i), 3) + "  0  0\n");
        }
      }
      if (v3) out.append("M  V30 END ATOM\nM  V30 BEGIN BOND\n");
      for (int row = 0; row < n - 1; row++) {
        int i = swap ? n - 2 - row : row;
        int a = index[EDGE[i][0]], b = index[EDGE[i][1]];
        int order = (oxidized && i == 1) || (alkene && i == 5) ? 2 : 1;
        int cfg = !alkene && i == 5 ? (invert ? 3 : 1) : 0;
        if (v3) {
          out.append("M  V30 " + (row + 1) + " " + order + " " + a + " " + b
              + (cfg == 0 ? "" : " CFG=" + cfg) + "\n");
        } else {
          out.append(field(a, 3) + field(b, 3) + field(order, 3) + field(cfg == 3 ? 6 : cfg, 3)
              + "  0  0  0\n");
        }
      }
      if (!v3) return out + "M  END\n";
      out.append("M  V30 END BOND\n");
      if (!alkene)
        out.append("M  V30 BEGIN COLLECTION\nM  V30 MDLV30/STEABS ATOMS=(1 1)\nM  V30 END COLLECTION\n");
      return out + "M  V30 END CTAB\n";
    }
  }

  private static void checkMolecule(Side side, StereoMolecule m) {
    boolean alkene = side.alkene, invert = side.invert, oxidized = side.oxidized;
    m.ensureHelperArrays(cHelperCIP);
    int n = alkene ? 9 : 7;
    assertEquals(n, m.getAllAtoms());
    assertEquals(n - 1, m.getAllBonds());
    int[] ix = new int[n];
    Arrays.fill(ix, -1);
    for (int a = 0; a < n; a++)
      for (int i = 0; i < n; i++)
        if (side.map(i) == m.getAtomMapNo(a)) ix[i] = a;
    int[] h = {alkene ? 0 : 1, oxidized ? 1 : 2, oxidized ? 0 : 1, 2, 0, 3, 0, 0, 0};
    for (int i = 0; i < n; i++) {
      assertTrue(ix[i] >= 0);
      assertEquals(!alkene && i == 6 ? 9 : Z[i], m.getAtomicNo(ix[i]));
      assertEquals(0, m.getAtomMass(ix[i]));
      assertEquals(0, m.getAtomCharge(ix[i]));
      assertEquals(h[i], m.getImplicitHydrogens(ix[i]));
      if (alkene || i != 0) assertEquals(cAtomCIPParityNone, m.getAtomCIPParity(ix[i]));
    }
    for (int i = 0; i < n - 1; i++) {
      int bond = m.getBond(ix[EDGE[i][0]], ix[EDGE[i][1]]);
      assertTrue(bond >= 0);
      boolean carbonyl = oxidized && i == 1;
      boolean doubleSite = alkene && i == 5;
      assertEquals(carbonyl || doubleSite ? 2 : 1, m.getBondOrder(bond));
      if (!doubleSite) assertEquals(cBondCIPParityNone, m.getBondCIPParity(bond));
    }
    // CH2OMe outranks CH2OH at the O-C versus O-H comparison.
    // CHO then outranks CH2OMe at O,O,H versus O,H,H.
    if (alkene) {
      int bond = m.getBond(ix[0], ix[6]);
      // The lower methoxymethyl arm and upper Cl start opposite.
      boolean odd = (ix[3] > ix[1]) ^ (ix[8] > ix[7]);
      assertEquals(invert ^ odd ? cBondParityZor2 : cBondParityEor1, m.getBondParity(bond));
      assertEquals(invert ^ oxidized ? cBondCIPParityZorM : cBondCIPParityEorP, m.getBondCIPParity(bond));
    } else {
      // F, methoxymethyl, hydroxymethyl are clockwise with H away.
      boolean odd = (ix[6] > ix[3]) ^ (ix[6] > ix[1]) ^ (ix[3] > ix[1]);
      assertEquals(invert ^ odd ? cAtomParity2 : cAtomParity1, m.getAtomParity(ix[0]));
      assertEquals(cESRTypeAbs, m.getAtomESRType(ix[0]));
      assertEquals(invert ^ oxidized ? cAtomCIPParitySorP : cAtomCIPParityRorM, m.getAtomCIPParity(ix[0]));
    }
  }

  private static Reaction read(String text, boolean forceTables) throws Exception {
    var r = new Reaction();
    assertTrue(new RXNFileParser().parse(r, text, forceTables));
    return r;
  }

  private static void check(Reaction r, Side left, Side right) {
    assertEquals(1, r.getReactants());
    assertEquals(1, r.getProducts());
    assertEquals(0, r.getCatalysts());
    checkMolecule(left, r.getReactant(0));
    checkMolecule(right, r.getProduct(0));
  }

  private static void panel(boolean alkene) throws Exception {
    // Cross the two formats and map schemes with both chemical states,
    // both drawn geometries and both row orders independently on each side.
    for (int mask = 0; mask < 256; mask++) {
      boolean v3 = (mask & 1) != 0, complement = (mask & 2) != 0;
      Side a = new Side(alkene, (mask & 4) != 0, (mask & 8) != 0, (mask & 16) != 0, complement);
      Side b = new Side(alkene, (mask & 32) != 0, (mask & 64) != 0, (mask & 128) != 0, complement);
      String record = v3
          ? "$RXN V3000\npriority\n  OCL-RS\n\nM  V30 COUNTS 1 1\nM  V30 BEGIN REACTANT\n"
              + a.table(true) + "M  V30 END REACTANT\nM  V30 BEGIN PRODUCT\n" + b.table(true)
              + "M  V30 END PRODUCT\nM  END\n"
          : "$RXN\npriority\n  OCL-RS\n\n  1  1\n" + a.table(false) + b.table(false);
      Reaction r = read(record, true);
      check(r, a, b);
      String v2Text = new RXNFileCreator(r).getRXNfile();
      String v3Text = new RXNFileV3Creator(r).getRXNfile();
      for (String text : new String[] {v2Text, v3Text}) {
        check(read(text, true), a, b);
        check(read(text, false), a, b);
        String comment = text.lines().skip(3).findFirst().orElseThrow();
        assertTrue(comment.startsWith(RXNFileCreator.RXN_CODE_TAG));
        check(ReactionEncoder.decode(comment.substring(RXNFileCreator.RXN_CODE_TAG.length()), false), a, b);
      }
      check(r, a, b);
    }
  }

  @Test
  void tetrahedral() throws Exception {
    panel(false);
  }

  @Test
  void alkene() throws Exception {
    panel(true);
  }
}
