import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.*;
import com.actelion.research.chem.reaction.Reaction;
import java.util.*;
import org.junit.jupiter.api.Test;

class ReactionAlleneTest {
  private static final boolean PIN = true;
  private static final int[] X = {-1, 0, 1, -2, 2, -2},
      Y = {0, 0, 0, 1, -1, -1},
      MAP = {34, 13, 57, 63, 26, 0};
  private static final String[] ELEMENT = {"C", "C", "C", "F", "Cl", "H"};
  private static final int[][] EDGES = {{0, 1}, {1, 2}, {0, 3}, {2, 4}, {0, 5}};

  private static int[] order(int n, int rank) {
    List<Integer> pool = new ArrayList<>();
    for (int i = 0; i < n; i++) pool.add(i);
    int[] result = new int[n];
    for (int i = 0; i < n; i++) {
      result[i] = pool.remove(rank % (n - i));
      rank /= n - i;
    }
    return result;
  }

  private static String field(int n) {
    String v = Integer.toString(n);
    return " ".repeat(3 - v.length()) + v;
  }

  private static String coord(int n) {
    String v = n + ".0000";
    return " ".repeat(10 - v.length()) + v;
  }

  // File y increases upwards. F is above the left end, Cl below the right end.
  // Put optional ordinary H first so that helper generation changes file indices.
  private record Drawing(
      int atomOrder,
      int bondOrder,
      boolean right,
      int cfg,
      boolean chiral,
      String collection,
      boolean h) {
    String table(boolean v3) {
      int n = h ? 6 : 5;
      var s =
          new StringBuilder(
              v3
                  ? "M  V30 BEGIN CTAB\nM  V30 COUNTS "
                      + n
                      + " "
                      + (n - 1)
                      + " 0 0 0\nM  V30 BEGIN ATOM\n"
                  : "$MOL\nallene\n  OCL-RS\n\n"
                      + field(n)
                      + field(n - 1)
                      + "  0  0"
                      + field(chiral ? 1 : 0)
                      + "  0  0  0  0  0999 V2000\n");
      int[] a = order(5, atomOrder), index = new int[n];
      for (int j = 1; j <= n; j++) {
        int i = h && j == 1 ? 5 : a[j - (h ? 2 : 1)];
        index[i] = j;
        if (v3)
          s.append(
              "M  V30 " + j + " " + ELEMENT[i] + " " + X[i] + " " + Y[i] + " 0 " + MAP[i] + "\n");
        else
          s.append(
              coord(X[i])
                  + coord(Y[i])
                  + coord(0)
                  + " "
                  + ELEMENT[i]
                  + " ".repeat(3 - ELEMENT[i].length())
                  + " 0  0  0  0  0  0  0  0  0"
                  + field(MAP[i])
                  + "  0  0\n");
      }
      if (v3) s.append("M  V30 END ATOM\nM  V30 BEGIN BOND\n");
      int[] bonds = order(4, bondOrder);
      for (int j = 1; j < n; j++) {
        int i = h && j == 1 ? 4 : bonds[j - (h ? 2 : 1)];
        int from = index[EDGES[i][0]],
            to = index[EDGES[i][1]],
            type = i < 2 ? 2 : 1,
            c = i == (right ? 3 : 2) ? cfg : 0;
        if (v3)
          s.append(
              "M  V30 "
                  + j
                  + " "
                  + type
                  + " "
                  + from
                  + " "
                  + to
                  + (c == 0 ? "" : " CFG=" + c)
                  + "\n");
        else
          s.append(
              field(from) + field(to) + field(type) + field(c == 1 ? 1 : 2 * c) + "  0  0  0\n");
      }
      if (!v3) return s + "M  END\n";
      s.append("M  V30 END BOND\n");
      if (collection != null)
        s.append(
            "M  V30 BEGIN COLLECTION\nM  V30 MDLV30/"
                + collection
                + " ATOMS=(1 "
                + index[1]
                + ")\nM  V30 END COLLECTION\n");
      return s + "M  V30 END CTAB\n";
    }
  }

  private static String rxn(boolean v3, Drawing a, Drawing b) {
    return (v3 ? "$RXN V3000" : "$RXN")
        + "\nexchange\n  OCL-RS\nindependent\n"
        + (v3 ? "M  V30 COUNTS 1 1\nM  V30 BEGIN REACTANT\n" : "  1  1\n")
        + a.table(v3)
        + (v3 ? "M  V30 END REACTANT\nM  V30 BEGIN PRODUCT\n" : "")
        + b.table(v3)
        + (v3 ? "M  V30 END PRODUCT\nM  END\n" : "");
  }

  private static Reaction read(String text, boolean tables) throws Exception {
    Reaction r = new Reaction();
    assertTrue(new RXNFileParser().parse(r, text, tables));
    assertEquals(1, r.getReactants());
    assertEquals(1, r.getProducts());
    return r;
  }

  private static int mapped(StereoMolecule m, int map) {
    for (int a = 0; a < m.getAllAtoms(); a++) if (m.getAtomMapNo(a) == map) return a;
    throw new AssertionError("Missing map " + map);
  }

  private static String check(StereoMolecule m, int cfg, int type, boolean h) throws Exception {
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(h ? 6 : 5, m.getAllAtoms());
    assertEquals(h ? 5 : 4, m.getAllBonds());
    assertEquals(5, m.getAtoms());
    int[] ix = new int[m.getAllAtoms()];
    for (int i = 0; i < ix.length; i++) {
      ix[i] = mapped(m, MAP[i]);
      assertEquals(ELEMENT[i], m.getAtomLabel(ix[i]));
      assertEquals(0, m.getAtomCharge(ix[i]));
    }
    for (int i = 0; i < ix.length - 1; i++) {
      int b = m.getBond(ix[EDGES[i][0]], ix[EDGES[i][1]]);
      assertTrue(b >= 0);
      assertEquals(i < 2 ? 2 : 1, m.getBondOrder(b));
    }
    assertEquals(h ? 0 : 1, m.getImplicitHydrogens(ix[0]));
    assertEquals(1, m.getImplicitHydrogens(ix[2]));
    int center = ix[1];
    assertTrue(m.isCentralAlleneAtom(center));
    assertEquals(center, m.findAlleneCenterAtom(ix[0]));
    assertEquals(center, m.findAlleneCenterAtom(ix[2]));
    assertEquals(type, m.getAtomESRType(center));
    if (cfg == 0) assertEquals(cAtomParityUnknown, m.getAtomParity(center));
    else {
      m.validate();
      assertEquals(1, m.getStereoCenterCount());
      if (type == cESRTypeAbs)
        assertEquals(
            cfg == 3 ? cAtomCIPParityRorM : cAtomCIPParitySorP, m.getAtomCIPParity(center));
    }
    m.ensureHelperArrays(cHelperSymmetrySimple);
    assertEquals(type, m.getAtomESRType(center));
    return m.getIDCode();
  }

  @Test
  void externalAxes() throws Exception {
    Map<Integer, Set<String>> ids = Map.of(1, new HashSet<>(), 3, new HashSet<>());
    int count = 0;
    for (boolean v : List.of(false, true))
      for (int atoms = 0; atoms < 120; atoms++)
        for (int bonds = 0; bonds < 24; bonds++) {
          boolean right = (atoms + bonds) % 2 == 1;
          int cfg = (atoms + bonds / 2) % 2 == 0 ? 1 : 3;
          var a = new Drawing(atoms, bonds, right, cfg, true, "STEABS", false);
          var b = new Drawing(119 - atoms, 23 - bonds, !right, 4 - cfg, true, "STEABS", false);
          var r = read(rxn(v, a, b), true);
          ids.get(cfg).add(check(r.getReactant(0), cfg, cESRTypeAbs, false));
          ids.get(4 - cfg).add(check(r.getProduct(0), 4 - cfg, cESRTypeAbs, false));
          count++;
        }
    assertEquals(5760, count);
    assertEquals(1, ids.get(1).size());
    assertEquals(1, ids.get(3).size());
    assertNotEquals(ids.get(1), ids.get(3));
  }

  @Test
  void exchangeRoutes() throws Exception {
    for (boolean v : List.of(false, true))
      for (int cfg : new int[] {1, 3})
        for (int product : new int[] {1, 3})
          for (int i = 0; i < 12; i++) {
            var a = new Drawing(i * 9, i, i % 2 == 0, cfg, true, "STEABS", false);
            var b = new Drawing(119 - i * 9, 23 - i, i % 2 != 0, product, true, "STEABS", false);
            var r = read(rxn(v, a, b), true);
            String left = check(r.getReactant(0), cfg, cESRTypeAbs, false);
            String right = check(r.getProduct(0), product, cESRTypeAbs, false);
            assertEquals(cfg == product, left.equals(right));
            for (String s :
                List.of(new RXNFileCreator(r).getRXNfile(), new RXNFileV3Creator(r).getRXNfile()))
              for (boolean tables : List.of(true, false)) {
                var copy = read(s, tables);
                assertEquals(left, check(copy.getReactant(0), cfg, cESRTypeAbs, false));
                assertEquals(right, check(copy.getProduct(0), product, cESRTypeAbs, false));
              }
          }
  }

  @Test
  void unspecifiedAndRelative() throws Exception {
    for (boolean v : List.of(true, false)) {
      var unknown = new Drawing(34, 7, true, 0, true, null, false);
      var known = new Drawing(34, 7, true, 3, true, null, false);
      var r = read(rxn(v, unknown, known), true);
      String id = check(r.getReactant(0), 0, cESRTypeAbs, false);
      assertNotEquals(id, check(r.getProduct(0), 3, cESRTypeAbs, false));
      assertThrows(AssertionError.class, () -> check(r.getProduct(0), 1, cESRTypeAbs, false));
      for (int type : new int[] {cESRTypeAnd, cESRTypeOr}) {
        if (!v && type == cESRTypeOr) continue;
        String group = type == cESRTypeAnd ? "STERAC2" : "STEREL2";
        var left = new Drawing(0, 0, false, 1, false, group, false);
        var right = new Drawing(119, 23, true, 3, false, group, false);
        var rel = read(rxn(v, left, right), true);
        String rac = check(rel.getReactant(0), 1, type, false);
        assertEquals(rac, check(rel.getProduct(0), 3, type, false));
        assertNotEquals(id, rac);
        assertEquals(
            rac,
            check(
                read(new RXNFileV3Creator(rel).getRXNfile(), true).getReactant(0), 1, type, false));
      }
    }
  }

  @Test
  void eitherOwner() throws Exception {
    for (boolean v : List.of(false, true))
      for (boolean h : List.of(false, true))
        for (int i = 0; i < 120; i++) {
          var a = new Drawing(i, i % 24, i % 2 == 0, 2, true, null, h);
          var b = new Drawing(119 - i, 23 - i % 24, i % 2 != 0, 1, true, null, h);
          var r = read(rxn(v, a, b), true);
          String either = check(r.getReactant(0), 2, PIN ? cESRTypeAbs : cESRTypeAnd, h);
          String definite = check(r.getProduct(0), 1, cESRTypeAbs, h);
          assertEquals(PIN, either.equals(definite));
        }
  }

  @Test
  void collectionOverrides() throws Exception {
    for (String group : List.of("STERAC3", "STEREL2", "STEABS"))
      for (boolean h : List.of(true, false)) {
        var a = new Drawing(91, 20, true, 2, true, group, h);
        var b = new Drawing(119, 1, false, 1, true, group, h);
        int type =
            group.equals("STEABS")
                ? cESRTypeAbs
                : group.equals("STERAC3") ? cESRTypeAnd : cESRTypeOr;
        var r = read(rxn(true, a, b), true);
        assertEquals(check(r.getReactant(0), 2, type, h), check(r.getProduct(0), 1, type, h));
      }
  }

  private static StereoMolecule pair(boolean mixed, boolean separate, int cfg) {
    int[] x = mixed ? new int[] {-1, 0, 0, 1, 2, 3, 4} : new int[] {0, 1, 2, 3, 4, 5, 6, 7};
    int[] y = mixed ? new int[] {-1, 0, 1, -1, -1, -1, 0} : new int[] {-1, 0, 0, 0, 1, 1, 1, 0};
    var m = new StereoMolecule();
    for (int i = 0; i < x.length; i++) {
      int a = m.addAtom(i == 0 ? 9 : i == x.length - 1 ? 17 : mixed && i == 2 ? 35 : 6);
      m.setAtomX(a, x[i]);
      m.setAtomY(a, y[i]);
      m.setAtomMapNo(a, 11 + i, false);
    }
    m.addBond(1, 0, (cfg & 1) == 0 ? cBondTypeUp : cBondTypeDown);
    if (mixed) {
      m.addBond(1, 2, cBondTypeSingle);
      m.addBond(1, 3, cBondTypeSingle);
    } else {
      m.addBond(1, 2, cBondTypeDouble);
      m.addBond(2, 3, cBondTypeDouble);
      m.addBond(3, 4, cBondTypeSingle);
    }
    int last = x.length - 1;
    m.addBond(last - 3, last - 2, cBondTypeDouble);
    m.addBond(last - 2, last - 1, cBondTypeDouble);
    m.addBond(last - 1, last, (cfg & 2) == 0 ? cBondTypeUp : cBondTypeDown);
    m.setAtomESR(mixed ? 1 : 2, cESRTypeAnd, 0);
    m.setAtomESR(last - 2, cESRTypeAnd, separate ? 1 : 0);
    return m;
  }

  private static String groups(StereoMolecule m, boolean mixed, boolean separate) throws Exception {
    m.ensureHelperArrays(cHelperCIP);
    m.validate();
    int a = mapped(m, mixed ? 12 : 13), b = mapped(m, mixed ? 15 : 16);
    assertEquals(2, m.getStereoCenterCount());
    assertEquals(cESRTypeAnd, m.getAtomESRType(a));
    assertEquals(cESRTypeAnd, m.getAtomESRType(b));
    assertEquals(separate, m.getAtomESRGroup(a) != m.getAtomESRGroup(b));
    return m.getIDCode();
  }

  @Test
  void groupRoundTrip() throws Exception {
    for (boolean mixed : List.of(false, true))
      for (boolean separate : List.of(false, true)) {
        Set<String> original = new HashSet<>(), restored = new HashSet<>();
        for (int cfg = 0; cfg < 4; cfg++) {
          var m = pair(mixed, separate, cfg);
          String id = groups(m, mixed, separate);
          original.add(id);
          String file = new MolfileCreator(m).getMolfile();
          var copy = new MolfileParser().getCompactMolecule(file);
          String after = groups(copy, mixed, separate && !PIN);
          restored.add(after);
          assertEquals(!(separate && PIN), id.equals(after));
          var reaction = new Reaction();
          reaction.addReactant(new StereoMolecule(m));
          reaction.addProduct(new StereoMolecule(m));
          for (boolean v : List.of(true, false)) {
            String text =
                v
                    ? new RXNFileV3Creator(reaction).getRXNfile()
                    : new RXNFileCreator(reaction).getRXNfile();
            for (boolean tables : List.of(true, false)) {
              var r = read(text, tables);
              boolean merged = PIN && separate && !v && tables;
              String expected = merged ? after : id;
              assertEquals(expected, groups(r.getReactant(0), mixed, separate && !merged));
              assertEquals(expected, groups(r.getProduct(0), mixed, separate && !merged));
            }
          }
          assertEquals(id, groups(m, mixed, separate));
        }
        assertEquals(separate ? 1 : 2, original.size());
        assertEquals(separate && !PIN ? 1 : 2, restored.size());
      }
  }

  @Test
  void explicitGroupNumber() throws Exception {
    var parser = new MolfileParser();
    for (boolean axial : List.of(false, true))
      for (int group : new int[] {1, 5, 32}) {
        var m =
            axial ? pair(false, true, 0) : new SmilesParser().parseMolecule("F[C@H](Cl)[C@H](Br)I");
        int a = axial ? 2 : 1, b = axial ? 5 : 3;
        m.setAtomESR(a, cESRTypeAnd, 0);
        m.setAtomESR(b, cESRTypeAnd, 1);
        m.ensureHelperArrays(cHelperCIP);
        String id = m.getIDCode();
        int bond = m.getStereoBond(b) + 1;
        String table =
            new MolfileV3Creator(m)
                .getMolfile()
                .replaceAll("M  V30 MDLV30/STERAC2 ATOMS=.*\\R", "")
                .replace("MDLV30/STERAC1 ", "MDLV30/STERAC" + group + " ")
                .replaceAll("(M  V30 " + bond + " 1 [0-9]+ [0-9]+ CFG=)[13]", "$1x")
                .replace("CFG=x", "CFG=2");
        assertTrue(table.contains("CFG=2"));
        assertTrue(table.contains("MDLV30/STERAC" + group + " "));
        var copy = parser.getCompactMolecule(table);
        copy.ensureHelperArrays(cHelperCIP);
        assertEquals(cESRTypeAnd, copy.getAtomESRType(a));
        assertEquals(PIN && axial ? cESRTypeAbs : cESRTypeAnd, copy.getAtomESRType(b));
        if (!PIN || !axial)
          assertEquals(PIN && group == 1, copy.getAtomESRGroup(a) == copy.getAtomESRGroup(b));
        assertEquals(!PIN || !axial && group != 1, id.equals(copy.getIDCode()));
        var clean = parser.getCompactMolecule(new MolfileV3Creator(m).getMolfile());
        assertEquals(id, clean.getIDCode());
      }
  }
}
