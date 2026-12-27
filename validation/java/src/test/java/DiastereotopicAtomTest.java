import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.contrib.DiastereotopicAtomID.*;
import static com.actelion.research.chem.contrib.HydrogenHandler.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.contrib.DiastereotopicAtomID;
import java.io.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.ResourceLock;
import org.junit.jupiter.api.parallel.Resources;

class DiastereotopicAtomTest {
  private static final boolean PIN = true;

  private static StereoMolecule read(String text) {
    var p = new SmilesParser(SmilesParser.MODE_MAKE_HYDROGEN_EXPLICIT);
    p.setRandomSeed(42);
    var m = p.parseMolecule(text);
    assertNotNull(m, text);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static StereoMolecule expanded(String text) {
    var m = read(text);
    addImplicitHydrogens(m);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static void partition(String[] ids, String expected) {
    assertEquals(expected.length(), ids.length);
    for (int i = 0; i < ids.length; i++) {
      assertNotNull(ids[i]);
      for (int j = 0; j < i; j++)
        assertEquals(
            expected.charAt(i) == expected.charAt(j), ids[i].equals(ids[j]), i + " and " + j);
    }
  }

  @Test
  void homotopicAndEnantiotopic() {
    partition(getAtomIds(expanded("C")), "abbbb");
    partition(getAtomIds(expanded("CC")), "aabbbbbb");
    partition(getAtomIds(expanded("C=C")), "aabbbb");
    // Replacing either methylene H in ethanol gives mirror products.
    partition(getAtomIds(expanded("CCO")), "abcdddeef");
    partition(getAtomIds(read("CC(C)O")), "abac");
    partition(getAtomIds(read("Cc1ccccc1")), "abcdedc");
  }

  @Test
  void diastereotopicHydrogens() {
    // The fixed alcohol configuration survives replacement of one CH2 hydrogen.
    for (String marker : List.of("@", "@@")) {
      var m = expanded("CC[C" + marker + "H](O)C");
      int parity = m.getAtomCIPParity(2);
      String id = m.getIDCode();
      String[] ids = getAtomIds(m);
      assertEquals(2, m.getConnAtom(5, 0)); // [C@H] supplies one H before expansion.
      partition(ids, "abcdefggghijkkk");
      assertArrayEquals(ids, getAtomIds(m));
      m.ensureHelperArrays(cHelperCIP);
      assertEquals(parity, m.getAtomCIPParity(2));
      assertEquals(id, m.getIDCode());
    }
    // The two terminal H sites of propene lead to E and Z products.
    partition(getAtomIds(expanded("CC=C")), "abcdddefg");
  }

  @Test
  void valine() {
    for (String marker : List.of("@", "@@")) {
      // Use an implicit alpha H so the only explicit H in the expanded
      // graph are those added by the contrib helper.
      String text = "CC(C)[C" + marker + "H](N)C(=O)O";
      var p = new SmilesParser();
      p.setRandomSeed(42);
      var m = p.parseMolecule(text);
      m.ensureHelperArrays(cHelperCIP);
      var h = new StereoMolecule(m);
      addImplicitHydrogens(h);
      h.ensureHelperArrays(cHelperCIP);
      String id = m.getIDCode();
      String[] bare = getAtomIds(m), full = getAtomIds(h);
      partition(bare, "abcdefgh");
      partition(full, "abcdefghiiijkkklmmn");
      // The invented wedge has no unique orientation. Compare the
      // unordered methyl pair before and after hydrogen expansion.
      assertEquals(Set.of(bare[0], bare[2]), Set.of(full[0], full[2]));
      for (int i = 0; i < 8; i++) if (i != 0 && i != 2) assertEquals(bare[i], full[i]);
      assertEquals(id, m.getIDCode());
      assertEquals(id, h.getIDCode());
    }
  }

  @Test
  void groupChoice() {
    for (int type : new int[] {cESRTypeAbs, cESRTypeAnd, cESRTypeOr}) {
      var m = read("ClC(F)Br");
      assertEquals(-1, m.getStereoBond(1));
      addMissingChirality(m, type);
      m.ensureHelperArrays(cHelperCIP);
      int wedge = m.getStereoBond(1);
      assertTrue(wedge >= 0);
      assertEquals(1, m.getBondAtom(0, wedge));
      assertEquals(type, m.getAtomESRType(1));
      if (type != cESRTypeAbs) assertEquals(0, m.getAtomESRGroup(1));
      addMissingChirality(m);
      assertEquals(type, m.getAtomESRType(1));
    }
  }

  @Test
  @ResourceLock(Resources.SYSTEM_OUT)
  void diagnostics() {
    assertNotNull(new DiastereotopicAtomID());
    assertEquals(0, getAtomIds(new StereoMolecule()).length);
    var m = read("CC(C)O");
    String[] ids = getAtomIds(m);
    StringBuilder expected = new StringBuilder();
    for (int i = 0; i < ids.length; i++) expected.append(i + " - " + ids[i] + "\n");
    assertEquals(expected.toString(), DiastereotopicAtomID.test(m));
    var saved = System.out;
    var bytes = new ByteArrayOutputStream();
    try (var log = new PrintStream(bytes)) {
      System.setOut(log);
      markDiastereotopicAtoms(m);
    } finally {
      System.setOut(saved);
    }
    assertEquals(4, bytes.toString().lines().count());
    for (int i = 0; i < 4; i++)
      assertEquals(List.of("0", "1", "0", "2").get(i), m.getAtomCustomLabel(i));
  }

  @Test
  void partialButane() {
    // One of the two H on each middle carbon is explicit. The four
    // sites are equivalent under end reversal and mirror equivalence.
    for (int mask :
        new int[] {cHelperNeighbours, cHelperRings, cHelperParities, cHelperCIP, cHelperAll}) {
      for (boolean swap : new boolean[] {false, true}) {
        var m = read("CC([H])C([H])C");
        if (swap) m.swapBonds(3, 4);
        m.ensureHelperArrays(mask);
        assertEquals(4, m.getAtoms());
        assertEquals(6, m.getAllAtoms());
        for (int i : new int[] {1, 3}) {
          assertEquals(1, m.getImplicitHydrogens(i));
          assertEquals(1, m.getExplicitHydrogens(i));
        }
        String[] ids = getAtomIds(m);
        partition(ids, PIN ? "ababcd" : "ababcc");
        assertArrayEquals(ids, getAtomIds(m));
      }
    }
  }

  @Test
  void sourceBonds() {
    var m = read("CC([H])C([H])F");
    int[] types = new int[4];
    addMissingChirality(m, cESRTypeOr);
    for (int b = 0; b < m.getAllBonds(); b++) if (m.isStereoBond(b)) types[m.getBondAtom(0, b)]++;
    assertArrayEquals(PIN ? new int[] {0, 0, 0, 2} : new int[] {0, 1, 0, 1}, types);
    assertEquals(cESRTypeOr, m.getAtomESRType(1));
    assertEquals(cESRTypeOr, m.getAtomESRType(3));
  }

  private static StereoMolecule relabel(StereoMolecule m, int code) {
    var n = new StereoMolecule();
    int[] map = new int[6];
    var atoms = new ArrayList<>(List.of(0, 1, 2, 3, 4, 5));
    var bonds = new ArrayList<>(List.of(0, 1, 2, 3, 4));
    int bondCode = (code * 17 + 19) % 120;
    for (int k = 6; k > 0; k--) {
      int i = atoms.remove(code % k);
      code /= k;
      map[i] = n.addAtom(m.getAtomicNo(i));
      n.setAtomX(map[i], m.getAtomX(i));
      n.setAtomY(map[i], m.getAtomY(i));
      n.setAtomMapNo(map[i], i + 1, false);
    }
    for (int k = 5; k > 0; k--) {
      int b = bonds.remove(bondCode % k);
      bondCode /= k;
      n.addBond(map[m.getBondAtom(0, b)], map[m.getBondAtom(1, b)], cBondTypeSingle);
    }
    return n;
  }

  @Test
  void freshOrder() {
    var m = read("CC([H])C([H])C");
    int split = 0, missing = 0;
    for (int code = 0; code < 720; code++) {
      var n = relabel(m, code);
      String[] ids = getAtomIds(n);
      String[] mapped = new String[6];
      for (int i = 0; i < 6; i++) mapped[n.getAtomMapNo(i) - 1] = ids[i];
      boolean separate = !mapped[4].equals(mapped[5]);
      partition(mapped, separate ? "ababcd" : "ababcc");
      if (separate) split++;
      n.ensureHelperArrays(cHelperCIP);
      int wedges = 0;
      for (int i = 0; i < 4; i++) if (n.getStereoBond(i) >= 0) wedges++;
      if (wedges != 2) missing++;
    }
    assertEquals(PIN ? 264 : 0, split);
    assertEquals(PIN ? 288 : 0, missing);
  }

  @Test
  void formulaControls() {
    assertEquals(0, getNumberOfHydrogens(new StereoMolecule()));
    assertEquals(4, getNumberOfHydrogens(read("C")));
    assertEquals(2, getNumberOfHydrogens(read("[H][H]")));
    assertEquals(2, getNumberOfHydrogens(read("[2H]O[2H]")));
    assertEquals(1, getNumberOfHydrogens(read("[Na+].[H-]")));
    assertEquals(4, getNumberOfHydrogens(read("[2H]C([3H])O")));
  }

  @Test
  void partialCounts() {
    assertEquals(PIN ? 5 : 4, getNumberOfHydrogens(read("[H]C")));
    assertEquals(PIN ? 8 : 4, getNumberOfHydrogens(read("[NH4+].[Cl-]")));
    assertEquals(PIN ? 12 : 10, getNumberOfHydrogens(read("CC([H])C([H])C")));
    var m = read("CCO");
    addImplicitHydrogens(m, 0);
    assertEquals(PIN ? 9 : 6, getNumberOfHydrogens(m));
  }

  @Test
  void expandedCounts() {
    Map<String, Integer> formulas =
        Map.of("C", 4, "CCO", 6, "N", 3, "O", 2, "C1=CC=CC=C1", 6, "C#C", 2);
    for (var entry : new TreeMap<>(formulas).entrySet()) {
      var m = read(entry.getKey());
      int h = entry.getValue();
      assertEquals(h, getNumberOfHydrogens(m));
      int initial = m.getAllAtoms();
      addImplicitHydrogens(m);
      assertEquals(initial + h, m.getAllAtoms());
      assertEquals(PIN ? 2 * h : h, getNumberOfHydrogens(m));
    }
    assertEquals(PIN ? 6 : 4, getNumberOfHydrogens(expanded("[2H]C([3H])O")));
  }
}
