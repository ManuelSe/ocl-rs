import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.SmilesParser.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class AromaticHydrogenTest {
  private static final boolean PIN = true;
  private static final int H = MODE_MAKE_HYDROGEN_EXPLICIT;
  private static final String FULL = "[cH]1[cH][cH][cH][cH][cH]1";

  private static StereoMolecule read(String s, int mode) throws Exception {
    var p = new SmilesParser(mode);
    p.setRandomSeed(42);
    var m = new StereoMolecule();
    p.parse(m, s);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static void check(
      StereoMolecule m,
      int hydrogen,
      int explicit,
      int aromaticAtoms,
      int aromaticBonds,
      int doubles,
      int radicals,
      int charge) {
    int h = 0, a = 0, b = 0, d = 0, r = 0, q = 0;
    for (int i = 0; i < m.getAtoms(); i++) {
      h += m.getAllHydrogens(i);
      if (m.isAromaticAtom(i)) a++;
      if (m.getAtomRadical(i) != 0) r++;
      q += m.getAtomCharge(i);
    }
    for (int i = m.getAtoms(); i < m.getAllAtoms(); i++) {
      assertEquals(1, m.getAtomicNo(i));
      assertEquals(0, m.getAtomMass(i));
      assertEquals(1, m.getAllConnAtoms(i));
      assertEquals(1, m.getConnBondOrder(i, 0));
    }
    for (int i = 0; i < m.getBonds(); i++) {
      if (m.isAromaticBond(i)) b++;
      if (m.getBondOrder(i) == 2) d++;
    }
    assertArrayEquals(
        new int[] {hydrogen, explicit, aromaticAtoms, aromaticBonds, doubles, radicals, charge},
        new int[] {h, m.getAllAtoms() - m.getAtoms(), a, b, d, r, q});
  }

  @Test
  void benzene() throws Exception {
    var ref = read("C1=CC=CC=C1", 0);
    check(ref, 6, 0, 6, 6, 3, 0, 0);
    for (int mask = 0; mask < 64; mask++) {
      StringBuilder text = new StringBuilder();
      for (int i = 0; i < 6; i++) {
        text.append((mask & (1 << i)) == 0 ? "c" : "[cH]");
        if (i == 0 || i == 5) text.append('1');
      }
      String s = text.toString();
      var implicit = read(s, 0);
      check(implicit, 6, 0, 6, 6, 3, 0, 0);
      assertEquals(ref.getIDCode(), implicit.getIDCode(), s);
      var expanded = read(s, H);
      int n = Integer.bitCount(mask);
      if (PIN && n > 0) {
        // smiles-008. The pin excludes every bracketed carbon from pi bonding.
        // Each odd run of remaining carbons leaves a radical site.
        int run = 0, odd = 0;
        for (int k = 1; k <= 6; k++) {
          int i = (Integer.numberOfTrailingZeros(mask) + k) % 6;
          if ((mask & (1 << i)) == 0) run++;
          else {
            odd += run % 2;
            run = 0;
          }
        }
        check(expanded, 6 + n, n, 0, 0, (6 - n - odd) / 2, odd, 0);
        assertNotEquals(ref.getIDCode(), expanded.getIDCode(), s);
      } else {
        check(expanded, 6, n, 6, 6, 3, 0, 0);
        assertEquals(ref.getIDCode(), expanded.getIDCode(), s);
      }
    }
  }

  @Test
  void controls() throws Exception {
    String benzene = read("c1ccccc1", 0).getIDCode();
    var saturated = read("C1CCCCC1", H);
    check(saturated, 12, 0, 0, 0, 0, 0, 0);
    assertNotEquals(benzene, saturated.getIDCode());
    var alternating = read("[CH]1=[CH][CH]=[CH][CH]=[CH]1", H);
    check(alternating, 6, 6, 6, 6, 3, 0, 0);
    assertEquals(benzene, alternating.getIDCode());
    var separate = read("[H]c1ccccc1", H);
    check(separate, 6, 1, 6, 6, 3, 0, 0);
    assertEquals(benzene, separate.getIDCode());
    var deuterium = read("[2H]c1ccccc1", H);
    check(deuterium, 6, 0, 6, 6, 3, 0, 0);
    assertNotEquals(benzene, deuterium.getIDCode());
    check(read("[nH]1cccc1", H), 5, 1, 5, 5, 2, 0, 0);
    check(read("[cH-]1cccc1", H), 5, 1, 5, 5, 2, 0, -1);
  }

  @Test
  void heterocycles() throws Exception {
    for (String first : new String[] {"o", "s", "[nH]"}) {
      int h = first.equals("[nH]") ? 5 : 4;
      var m = read(first + "1[cH][cH][cH][cH]1", H);
      if (PIN) check(m, h + 4, h, 0, 0, 0, 0, 0);
      else {
        check(m, h, h, 5, 5, 2, 0, 0);
        assertEquals(
            read(first.toUpperCase(java.util.Locale.ROOT) + "1C=CC=C1", 0).getIDCode(),
            m.getIDCode());
      }
    }
    var pyridine = read("n1[cH][cH][cH][cH][cH]1", H);
    var pyridinium = read("[nH+]1ccccc1", H);
    if (PIN) {
      check(pyridine, 10, 5, 0, 0, 0, 1, 0);
      check(pyridinium, 7, 1, 0, 0, 2, 1, 1);
    } else {
      check(pyridine, 5, 5, 6, 6, 3, 0, 0);
      check(pyridinium, 6, 1, 6, 6, 3, 0, 1);
      assertEquals(read("N1=CC=CC=C1", 0).getIDCode(), pyridine.getIDCode());
      assertEquals(read("[NH+]1=CC=CC=C1", 0).getIDCode(), pyridinium.getIDCode());
    }
  }

  @Test
  void fused() throws Exception {
    var m = read("[cH]1[cH][cH]c2[cH][cH][cH][cH]c2[cH]1", H);
    assertEquals(10, m.getAtoms());
    assertEquals(11, m.getBonds());
    if (PIN) check(m, 16, 8, 0, 0, 1, 0, 0);
    else {
      check(m, 8, 8, 10, 11, 5, 0, 0);
      assertEquals(read("C1=CC=C2C=CC=CC2=C1", 0).getIDCode(), m.getIDCode());
    }
  }

  @Test
  void mapped() throws Exception {
    String ring = "[13cH:11]1[cH:12][cH:13][cH:14][cH:15][cH:16]1";
    var parser = new SmilesParser(H);
    parser.setRandomSeed(42);
    var rxn = parser.parseReaction(ring + ">>" + ring);
    assertEquals(1, rxn.getReactants());
    assertEquals(1, rxn.getProducts());
    for (var m : new StereoMolecule[] {rxn.getReactant(0), rxn.getProduct(0)}) {
      m.ensureHelperArrays(cHelperCIP);
      int[] atom = new int[6];
      boolean[] seen = new boolean[6];
      assertEquals(6, m.getAtoms());
      for (int i = 0; i < 6; i++) {
        int k = m.getAtomMapNo(i) - 11;
        assertFalse(seen[k]);
        seen[k] = true;
        atom[k] = i;
        assertEquals(6, m.getAtomicNo(i));
        assertEquals(k == 0 ? 13 : 0, m.getAtomMass(i));
      }
      for (int i = 0; i < 6; i++) assertTrue(m.getBond(atom[i], atom[(i + 1) % 6]) >= 0);
      if (PIN) check(m, 12, 6, 0, 0, 0, 0, 0);
      else {
        check(m, 6, 6, 6, 6, 3, 0, 0);
        assertEquals(read("[13CH]1=CC=CC=C1", 0).getIDCode(), m.getIDCode());
      }
      assertNotEquals(read("c1ccccc1", 0).getIDCode(), m.getIDCode());
    }
  }

  private static boolean matches(StereoMolecule q, String s) throws Exception {
    var search = new SSSearcher();
    search.setMol(q, read(s, 0));
    return search.isFragmentInMolecule();
  }

  @Test
  void aromaticQuery() throws Exception {
    for (int mode : new int[] {SMARTS_MODE_IS_SMARTS, SMARTS_MODE_IS_SMARTS | H}) {
      var q = read(FULL, mode);
      assertTrue(q.isFragment());
      boolean changed = PIN && (mode & H) != 0;
      assertEquals(!changed, matches(q, "c1ccccc1"));
      assertEquals(changed, matches(q, "C1CCCCC1"));
      assertFalse(matches(q, "Cc1ccccc1"));
      assertFalse(matches(q, "n1ccccc1"));
    }
  }
}
