import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.*;
import com.actelion.research.chem.reaction.Reaction;
import java.util.*;
import org.junit.jupiter.api.Test;

class MixedAxisFileTest {
  // File coordinates in hundredths of an angstrom. The biaryl bond joins
  // sites 0 and 6. The tetrahedral center at site 16 is attached to site 3.
  private static final int[][] XYZ = {
    {-75, 0, 0},
    {-145, 120, 0},
    {-285, 120, 0},
    {-355, 0, 0},
    {-285, -120, 0},
    {-145, -120, 0},
    {75, 0, 0},
    {145, 0, 120},
    {285, 0, 120},
    {355, 0, 0},
    {285, 0, -120},
    {145, 0, -120},
    {-65, 260, 0},
    {-65, -260, 0},
    {65, 0, 260},
    {65, 0, -260},
    {-505, 0, 0},
    {-605, 100, 100},
    {-605, -100, 100},
    {-605, 0, -100},
    {-340, 215, 0}
  };
  private static final String[] LABELS = "C C C C C C C C C C C C Br Cl I F C I Br F H".split(" ");
  private static final int[][] EXTRA = {
    {0, 6}, {1, 12}, {5, 13}, {7, 14}, {11, 15}, {3, 16}, {16, 17}, {16, 18}, {16, 19}, {2, 20}
  };
  private static final String HEADER =
      "mixed axes\n  OCL-RS            3D\n\n  0  0  0  0  0  0              0 V3000\n";
  private static final int ABS = cESRTypeAbs, AND = cESRTypeAnd, OR = cESRTypeOr;

  private record Group(int atom, int bond, boolean linked) {
    private static String token(int type, int number) {
      return switch (type) {
        case ABS -> "STEABS";
        case AND -> "STERAC" + number;
        case OR -> "STEREL" + number;
        default -> throw new AssertionError();
      };
    }
  }

  private static final Group ABSOLUTE = new Group(ABS, ABS, false);
  private static final Group LINKED = new Group(AND, AND, true);
  private static final Group SEPARATE = new Group(AND, AND, false);
  private static final List<Group> GROUPS =
      List.of(
          ABSOLUTE,
          LINKED,
          SEPARATE,
          new Group(AND, ABS, false),
          new Group(ABS, AND, false),
          new Group(OR, ABS, false),
          new Group(OR, AND, false));

  private static int atomId(int i, int layout) {
    return layout % 2 == 0 ? i + 1 : 101 + 7 * i;
  }

  private static int bondId(int i, int layout) {
    return layout % 2 == 0 ? i + 1 : 99 + 3 * i;
  }

  private static String table(int hand, Group g, int layout) {
    return table(hand, g, layout, 0);
  }

  private static String table(int hand, Group g, int layout, int swaps) {
    // Bit 0 chooses sparse identifiers, rotated blocks and a continued list.
    // Bit 1 reverses endpoints and record order. Bit 2 adds one ordinary H.
    boolean h = layout >= 4, reverse = (layout & 2) != 0;
    int n = h ? 21 : 20;
    List<String> atoms = new ArrayList<>(), bonds = new ArrayList<>();
    for (int i = 0; i < n; i++) {
      boolean flip =
          switch (i) {
            case 7, 8, 10, 11, 14, 15 -> (hand & 1) != 0;
            case 17, 18, 19 -> (hand & 2) != 0;
            default -> false;
          };
      int[] p = XYZ[i];
      int site = i;
      if ((i == 12 || i == 13) && (swaps & 1) != 0) site ^= 1;
      if ((i == 14 || i == 15) && (swaps & 2) != 0) site ^= 1;
      atoms.add(
          "M  V30 "
              + atomId(i, layout)
              + " "
              + LABELS[site]
              + " "
              + p[0] / 100.0
              + " "
              + p[1] / 100.0
              + " "
              + (flip ? -p[2] : p[2]) / 100.0
              + " "
              + (site + 1)
              + "\n");
    }
    for (int i = 0; i < n + 1; i++) {
      int a = i < 12 ? i : EXTRA[i - 12][0];
      int b = i < 12 ? (i % 6 == 5 ? i - 5 : i + 1) : EXTRA[i - 12][1];
      int type = i < 12 && i % 2 == 0 ? 2 : 1;
      bonds.add(
          "M  V30 "
              + bondId(i, layout)
              + " "
              + type
              + " "
              + atomId(reverse ? b : a, layout)
              + " "
              + atomId(reverse ? a : b, layout)
              + "\n");
    }
    if (reverse) {
      Collections.reverse(atoms);
      Collections.reverse(bonds);
    }
    if (layout % 2 != 0) {
      Collections.rotate(atoms, 5);
      Collections.rotate(bonds, -7);
    }
    int group = reverse ? 32 : 1;
    int second = g.atom == g.bond && g.atom != ABS && !g.linked ? 33 - group : group;
    String center =
        "M  V30 MDLV30/" + Group.token(g.atom, group) + " ATOMS=(1 " + atomId(16, layout) + ")\n";
    String axis =
        "M  V30 MDLV30/" + Group.token(g.bond, second) + " BONDS=(1 " + bondId(12, layout) + ")\n";
    if (layout % 2 != 0) axis = axis.replace("(1 ", "(1 -\nM  V30 ");
    return "M  V30 BEGIN CTAB\nM  V30 COUNTS "
        + n
        + " "
        + (n + 1)
        + " 0 0 0\nM  V30 BEGIN ATOM\n"
        + String.join("", atoms)
        + "M  V30 END ATOM\nM  V30 BEGIN BOND\n"
        + String.join("", bonds)
        + "M  V30 END BOND\nM  V30 BEGIN COLLECTION\n"
        + (reverse ? axis + center : center + axis)
        + "M  V30 END COLLECTION\nM  V30 END CTAB\n";
  }

  private static StereoMolecule read(MolfileParser parser, String text) {
    var m = new StereoMolecule();
    assertTrue(parser.parse(m, text));
    return m;
  }

  private static int[] locate(StereoMolecule m, int n) {
    assertEquals(n, m.getAllAtoms());
    assertEquals(n + 1, m.getAllBonds());
    int[] order = new int[n];
    Arrays.fill(order, -1);
    for (int a = 0; a < n; a++) {
      int site = m.getAtomMapNo(a) - 1;
      assertTrue(site >= 0 && site < n);
      assertEquals(-1, order[site]);
      order[site] = a;
      assertEquals(LABELS[site], m.getAtomLabel(a));
    }
    return order;
  }

  private static void membership(StereoMolecule m, int c, int b, Group g) {
    assertEquals(g.atom, m.getAtomESRType(c));
    assertEquals(g.bond, m.getBondESRType(b));
    int x = m.getAtomESRGroup(c), y = m.getBondESRGroup(b);
    assertEquals(g.atom == ABS, x == -1);
    assertEquals(g.bond == ABS, y == -1);
    assertEquals(g.linked, g.atom == g.bond && x >= 0 && x == y);
  }

  private static String check(StereoMolecule m, int hand, Group g, boolean h) {
    return check(m, hand, g, h, true);
  }

  private static String check(StereoMolecule m, int hand, Group g, boolean h, boolean spatial) {
    m.ensureHelperArrays(cHelperCIP);
    int[] a = locate(m, h ? 21 : 20);
    int c = a[16], b = m.getBond(a[0], a[6]);
    assertEquals(spatial, m.is3D());
    assertTrue(m.isBINAPChiralityBond(b));
    assertTrue(m.isAtomStereoCenter(c));
    assertEquals(1, m.getStereoCenterCount());
    assertEquals((hand & 1) == 0 ? cBondCIPParityEorP : cBondCIPParityZorM, m.getBondCIPParity(b));
    assertEquals((hand & 2) == 0 ? cAtomCIPParityRorM : cAtomCIPParitySorP, m.getAtomCIPParity(c));
    membership(m, c, b, g);
    for (int i = 0; i < 12; i++) assertTrue(m.isAromaticAtom(a[i]));
    for (int i = 0; i < (h ? 10 : 9); i++) {
      int[] edge = EXTRA[i];
      assertEquals(1, m.getBondOrder(m.getBond(a[edge[0]], a[edge[1]])));
    }
    return m.getIDCode();
  }

  // Avoid triggering any helper computation here. On the pin, axial-001
  // can clear an OR assignment when ring helpers are requested.
  private static int rawAxis(StereoMolecule m) {
    for (int b = 0; b < m.getAllBonds(); b++) {
      int x = m.getAtomMapNo(m.getBondAtom(0, b)), y = m.getAtomMapNo(m.getBondAtom(1, b));
      if (Math.min(x, y) == 1 && Math.max(x, y) == 7) return b;
    }
    throw new AssertionError("Missing biaryl bond");
  }

  @Test
  void rawAtomAndBondCollections() {
    var parser = new MolfileParser();
    for (int atom : new int[] {ABS, AND, OR})
      for (int bond : new int[] {ABS, AND, OR})
        for (boolean linked : new boolean[] {false, true}) {
          if (linked && (atom == ABS || atom != bond)) continue;
          Group g = new Group(atom, bond, linked);
          for (int layout = 7; layout >= 0; layout--) {
            String input = HEADER + table(layout % 4, g, layout) + "M  END\n";
            var m = parser.getCompactMolecule(input);
            assertNotNull(m);
            int[] a = locate(m, layout >= 4 ? 21 : 20);
            int b = rawAxis(m);
            membership(m, a[16], b, g);
            for (int i = 0; i < m.getAllAtoms(); i++)
              if (i != a[16]) assertEquals(ABS, m.getAtomESRType(i));
            for (int i = 0; i < m.getAllBonds(); i++)
              if (i != b) assertEquals(ABS, m.getBondESRType(i));
          }
        }
  }

  private static void checkWrittenCollections(String out, StereoMolecule m, Group g) {
    int center = locate(m, m.getAllAtoms())[16];
    int b = rawAxis(m);
    String atomLine =
        "M  V30 MDLV30/"
            + Group.token(g.atom, m.getAtomESRGroup(center) + 1)
            + " ATOMS=(1 "
            + (center + 1)
            + ")";
    String axisLine =
        "M  V30 MDLV30/"
            + Group.token(g.bond, m.getBondESRGroup(b) + 1)
            + " BONDS=(1 "
            + (b + 1)
            + ")";
    var actual = out.lines().filter(l -> l.startsWith("M  V30 MDLV30/")).toList();
    assertEquals(2, actual.size());
    assertTrue(actual.contains(atomLine));
    assertTrue(actual.contains(axisLine));
  }

  @Test
  void externalGeometry() {
    var parser = new MolfileParser();
    Set<String> ids = new HashSet<>();
    for (int hand = 0; hand < 4; hand++) {
      String expected = null;
      for (int layout = 7; layout >= 0; layout--) {
        var m = read(parser, HEADER + table(hand, ABSOLUTE, layout) + "M  END\n");
        String id = check(m, hand, ABSOLUTE, layout >= 4);
        // The reader converts to float and reverses y and z, a proper rotation.
        int[] order = locate(m, layout >= 4 ? 21 : 20);
        for (int i = 0; i < order.length; i++) {
          int z = XYZ[i][2];
          if ((i < 16 && (hand & 1) != 0) || (i >= 16 && (hand & 2) != 0)) z = -z;
          int a = order[i];
          assertEquals((float) (XYZ[i][0] / 100.0), m.getAtomX(a), 0);
          assertEquals((float) (-XYZ[i][1] / 100.0), m.getAtomY(a), 0);
          assertEquals((float) (-z / 100.0), m.getAtomZ(a), 0);
        }
        if (expected == null) expected = id;
        else assertEquals(expected, id);
      }
      assertTrue(ids.add(expected));
    }
  }

  @Test
  void mixedCollections() {
    var parser = new MolfileParser();
    for (Group g : GROUPS)
      for (int hand = 0; hand < 4; hand++)
        for (int layout = 7; layout >= 0; layout--) {
          var m = read(parser, HEADER + table(hand, g, layout) + "M  END\n");
          check(m, hand, g, layout >= 4);
          var out = new MolfileV3Creator(m, false).getMolfile();
          check(m, hand, g, layout >= 4);
          checkWrittenCollections(out, m, g);
          var copy = read(parser, out);
          check(copy, hand, g, layout >= 4);
        }
  }

  @Test
  void singleSiteChanges() {
    // Move the halogens at opposite ends of the axis independently. Retaining
    // their element identities and map numbers leaves the graph unchanged.
    for (int hand = 0; hand < 4; hand++)
      for (int mask = 0; mask < 4; mask++) {
        var parser = new MolfileParser();
        String input = HEADER + table(hand, ABSOLUTE, 0, mask) + "M  END\n";
        int expected = hand ^ (Integer.bitCount(mask) % 2);
        var m = read(parser, input);
        // The atom maps on each halogen continue to identify the same element.
        // Their neighbours have changed, so compare the resulting hand and identity.
        m.ensureHelperArrays(cHelperCIP);
        assertEquals(
            (expected & 1) == 0 ? cBondCIPParityEorP : cBondCIPParityZorM,
            m.getBondCIPParity(rawAxis(m)));
        var reference = read(parser, HEADER + table(expected, ABSOLUTE, 0) + "M  END\n");
        assertEquals(check(reference, expected, ABSOLUTE, false), m.getIDCode());
      }
  }

  // Draw a flat Kekulé form with one wedge on a ring bond and one to the
  // terminal fluorine. The narrow end is always at the stereogenic site.
  private static String flat(int hand, Group group, int wedge) {
    var text = new StringBuilder(HEADER.replace("3D", "2D"));
    boolean atoms = false, bonds = false;
    for (String line : table(0, group, 0).split("\n")) {
      if (line.startsWith("M  V30 END")) atoms = bonds = false;
      if (atoms || bonds) {
        String[] fields = line.substring(7).split(" ");
        int i = Integer.parseInt(fields[0]) - 1;
        if (atoms) {
          // Rotate the second ring into the page and flatten the tetrahedron.
          if ((i >= 6 && i <= 11) || i == 14 || i == 15) fields[3] = fields[4];
          fields[4] = "0";
        } else {
          // Choose the alternating bonds so that the chosen edge is single.
          if (i < 12 && i / 6 == wedge / 6) fields[1] = i % 2 == wedge % 2 ? "1" : "2";
          if (i == wedge && i % 6 == 5) {
            String a = fields[2];
            fields[2] = fields[3];
            fields[3] = a;
          }
        }
        line = "M  V30 " + String.join(" ", fields);
        if (bonds && i == wedge) {
          // A solid wedge to the higher-priority path on the right gives P.
          // Using the lower-priority path or changing ends reverses its effect.
          boolean up = ((hand & 1) == 0) ^ (wedge < 6) ^ (wedge % 6 == 5);
          line += up ? " CFG=1" : " CFG=3";
        }
        if (bonds && i == 20) line += (hand & 2) != 0 ? " CFG=1" : " CFG=3";
      }
      if (line.equals("M  V30 BEGIN ATOM")) atoms = true;
      if (line.equals("M  V30 BEGIN BOND")) bonds = true;
      text.append(line).append('\n');
    }
    return text + "M  END\n";
  }

  @Test
  void fourWedgeLocations() {
    var parser = new MolfileParser();
    for (var group : List.of(ABSOLUTE, LINKED, SEPARATE))
      for (int hand = 0; hand < 4; hand++) {
        var spatial = read(parser, HEADER + table(hand, group, 0) + "M  END\n");
        String reference = check(spatial, hand, group, false);
        for (int wedge : new int[] {0, 5, 6, 11}) {
          var m = read(parser, flat(hand, group, wedge));
          assertEquals(reference, check(m, hand, group, false, false));
          var copy = read(parser, new MolfileV3Creator(m, false).getMolfile());
          assertEquals(reference, check(copy, hand, group, false, false));
        }
      }
  }

  @Test
  void missingWedges() {
    var parser = new MolfileParser();
    var classes = new HashSet<String>();
    for (int hand = 0; hand < 4; hand++)
      for (int mask = 0; mask < 4; mask++) {
        String text = flat(hand, ABSOLUTE, 6);
        boolean axis = (mask & 1) != 0, center = (mask & 2) != 0;
        if (!axis) text = text.replaceAll("(M  V30 7 1 7 8) CFG=[13]", "$1");
        if (!center) text = text.replaceAll("(M  V30 21 1 17 20) CFG=[13]", "$1");
        var m = read(parser, text);
        m.ensureHelperArrays(cHelperCIP);
        int b = rawAxis(m);
        assertEquals(!axis, m.getBondParity(b) == cBondParityUnknown);
        assertEquals(!center, m.getAtomParity(16) == cAtomParityUnknown);
        assertEquals(
            axis ? ((hand & 1) == 0 ? cBondCIPParityEorP : cBondCIPParityZorM) : cBondCIPParityNone,
            m.getBondCIPParity(b));
        assertEquals(
            center
                ? ((hand & 2) == 0 ? cAtomCIPParityRorM : cAtomCIPParitySorP)
                : cAtomCIPParityNone,
            m.getAtomCIPParity(16));
        classes.add(m.getIDCode());
      }
    assertEquals(9, classes.size());
  }

  private static Reaction reaction(String input) throws Exception {
    var r = new Reaction();
    assertTrue(new RXNFileParser().parse(r, input, true));
    assertEquals(1, r.getReactants());
    assertEquals(1, r.getProducts());
    return r;
  }

  @Test
  void reactionTables() throws Exception {
    for (Group g : GROUPS)
      for (int left = 0; left < 4; left++)
        for (int right = 0; right < 4; right++) {
          String record =
              "$RXN V3000\n"
                  + "exchange\n"
                  + "  OCL-RS\n"
                  + "independent\n"
                  + "M  V30 COUNTS 1 1\n"
                  + "M  V30 BEGIN REACTANT\n"
                  + table(left, g, 3)
                  + "M  V30 END REACTANT\nM  V30 BEGIN PRODUCT\n"
                  + table(right, g, 0)
                  + "M  V30 END PRODUCT\nM  END\n";
          var r = reaction(record);
          check(r.getReactant(0), left, g, false);
          check(r.getProduct(0), right, g, false);
          var copy = reaction(new RXNFileV3Creator(r).getRXNfile());
          check(copy.getReactant(0), left, g, false);
          check(copy.getProduct(0), right, g, false);
        }
  }
}
