import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.contrib.HoseCodeCreator.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.contrib.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class HoseCodeTest {
  private static final boolean PIN = true;
  private static final int FULL = FULL_HOSE_CODE, CUT = HOSE_CODE_CUT_C_SP3_SP3;

  private static StereoMolecule model(String text) {
    var p = new SmilesParser();
    p.setRandomSeed(42);
    var m = p.parseMolecule(text);
    assertNotNull(m, text);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static StereoMolecule decoded(String code) {
    var m = new IDCodeParser().getCompactMolecule(code);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static int[] sizes(String[] codes) {
    int[] sizes = new int[codes.length];
    for (int i = 0; i < sizes.length; i++)
      sizes[i] = new IDCodeParser(false).getCompactMolecule(codes[i]).getAllAtoms();
    return sizes;
  }

  @Test
  void boundaries() {
    assertNotNull(new HoseCodeCreator());
    assertEquals(0, getHoseCodes(new StereoMolecule(), 3, FULL).length);
    var m = model("CCO");
    for (int type : new int[] {FULL, CUT}) {
      var empty = getHoseCodes(m, 0, type);
      assertEquals(3, empty.length);
      for (String[] root : empty) assertEquals(0, root.length);
      assertEquals(0, getHoseCodesFromDiaID(m.getIDCode(), 5, type).length);
      assertThrows(NegativeArraySizeException.class, () -> getHoseCodes(m, -1, type));
    }
    assertArrayEquals(new int[] {1}, sizes(getHoseCodes(model("C"), 6, FULL)[0]));
  }

  @Test
  void preparedEthanol() {
    var m = model("CCO");
    String identity = m.getIDCode();
    var full = getHoseCodes(m, 5, FULL);
    assertArrayEquals(new int[] {1, 2, 3}, sizes(full[0]));
    assertArrayEquals(new int[] {1, 3}, sizes(full[1]));
    assertArrayEquals(new int[] {1, 2, 3}, sizes(full[2]));
    for (var codes : full) assertEquals(identity, codes[codes.length - 1]);
    var cut = getHoseCodes(m, 4, CUT);
    assertArrayEquals(new int[] {1, 1, 1, 1}, sizes(cut[0]));
    for (int i : new int[] {1, 2}) assertArrayEquals(new int[] {1, 2, 2, 2}, sizes(cut[i]));
    assertEquals(identity, m.getIDCode());
    assertArrayEquals(Arrays.copyOf(full[2], 2), getHoseCodes(m, 2, FULL)[2]);
  }

  @Test
  void alternateRoute() {
    // In oxirane the oxygen gives an alternate path between the two carbons.
    var m = model("C1OC1");
    var cut = getHoseCodes(m, 5, CUT);
    assertArrayEquals(new int[] {1, 2, 3}, sizes(cut[0]));
    assertArrayEquals(new int[] {1, 3}, sizes(cut[1]));
    assertArrayEquals(new int[] {1, 2, 3}, sizes(cut[2]));
    // Once both endpoints are visited, the fragment contains the original edge.
    for (String[] row : cut) {
      assertEquals(m.getIDCode(), row[row.length - 1]);
      assertEquals(3, decoded(row[row.length - 1]).getAllBonds());
    }
  }

  @Test
  void disconnected() {
    var codes = getHoseCodes(model("CC.O"), 5, FULL);
    assertArrayEquals(new int[] {1, 2, 2, 2, 2}, sizes(codes[0]));
    assertArrayEquals(codes[0], codes[1]);
    assertArrayEquals(new int[] {1, 1, 1, 1, 1}, sizes(codes[2]));
    for (int i = 0; i < 5; i++) {
      assertEquals(codes[2][0], codes[2][i]);
      assertTrue(decoded(codes[2][i]).isFragment());
    }
  }

  private static boolean blocked(String text, int left, int type) {
    return type == CUT && text.charAt(left) == 'C' && text.charAt(left + 1) == 'C';
  }

  private static void checkPath(String text, int type) {
    var m = model(text);
    for (int i = 0; i < text.length(); i++) m.setAtomCustomLabel(i, "v" + i);
    var rows = getHoseCodes(m, 5, type);
    assertEquals(text.length(), rows.length);
    for (int root = 0; root < text.length(); root++) {
      // A path neighbourhood is an interval bounded by the first blocked
      // edge on each side. Cut edges connect two saturated carbons here.
      int lo = root, hi = root;
      while (lo > 0 && !blocked(text, lo - 1, type)) lo--;
      while (hi + 1 < text.length() && !blocked(text, hi, type)) hi++;
      int complete = lo == 0 && hi == text.length() - 1 ? Math.max(root - lo, hi - root) + 1 : 5;
      assertEquals(complete, rows[root].length, text);
      for (int distance = 0; distance < complete; distance++) {
        var part = decoded(rows[root][distance]);
        int first = Math.max(lo, root - distance), last = Math.min(hi, root + distance);
        assertEquals(last - first + 1, part.getAllAtoms());
        assertEquals(last - first, part.getAllBonds());
        assertEquals(last - first + 1 < text.length(), part.isFragment());
        int[] index = new int[text.length()];
        Arrays.fill(index, -1);
        for (int i = 0; i < part.getAtoms(); i++) {
          int k = Integer.parseInt(part.getAtomCustomLabel(i).substring(1));
          assertTrue(first <= k && k <= last);
          assertEquals(-1, index[k]);
          index[k] = i;
          assertEquals(text.charAt(k) == 'C' ? 6 : 8, part.getAtomicNo(i));
        }
        for (int i = first; i < last; i++) {
          int b = part.getBond(index[i], index[i + 1]);
          assertTrue(b >= 0);
          assertEquals(1, part.getBondOrder(b));
        }
      }
    }
  }

  @Test
  void labelledPaths() {
    for (int n = 1; n <= 4; n++)
      for (int bits = 0; bits < (1 << n); bits++) {
        StringBuilder text = new StringBuilder();
        for (int i = 0; i < n; i++) text.append((bits & (1 << i)) == 0 ? 'C' : 'O');
        checkPath(text.toString(), FULL);
        checkPath(text.toString(), CUT);
      }
  }

  @Test
  void markedRoots() {
    var m = model("[13CH3]CO");
    String[] ids = DiastereotopicAtomID.getAtomIds(m);
    for (int i = 0; i < 3; i++) {
      var row = getHoseCodesFromDiaID(ids[i], 6, FULL);
      assertArrayEquals(i == 1 ? new int[] {1, 3} : new int[] {1, 2, 3}, sizes(row));
      var root = decoded(row[0]);
      assertEquals(i == 2 ? "O*" : "C*", root.getAtomCustomLabel(0));
      assertEquals(i == 0 ? 18 : 5, root.getAtomMass(0));
      assertEquals(ids[i], row[row.length - 1]);
      var marked = decoded(ids[i]);
      int index = 0;
      while (marked.getAtomCustomLabel(index) == null) index++;
      assertArrayEquals(getHoseCodes(marked, 6, FULL)[index], row);
    }
    var cut = getHoseCodesFromDiaID(ids[0], 4, CUT);
    assertArrayEquals(new int[] {1, 1, 1, 1}, sizes(cut));
  }

  @Test
  void hydrogenMarker() {
    var m = model("CCO");
    HydrogenHandler.addImplicitHydrogens(m);
    m.ensureHelperArrays(cHelperCIP);
    var ids = DiastereotopicAtomID.getAtomIds(m);
    for (int i = 3; i < 9; i++) {
      var row = getHoseCodesFromDiaID(ids[i], 6, FULL);
      var root = decoded(row[0]);
      assertEquals("H*", root.getAtomCustomLabel(0));
      assertEquals(getAtomicNoFromLabel("X", cPseudoAtomX), root.getAtomicNo(0));
      assertEquals(ids[i], row[row.length - 1]);
      // The marked H is the sole hydrogen site kept in the graph.
      assertEquals(4, decoded(row[row.length - 1]).getAtoms());
    }
  }

  @Test
  void tetrahedralStereo() {
    String[][] first = null;
    for (String marker : List.of("@", "@@")) {
      var m = model("F[C" + marker + "H](Cl)Br");
      String[][] rows = getHoseCodes(m, 4, FULL);
      for (int i = 0; i < 4; i++) {
        assertArrayEquals(i == 1 ? new int[] {1, 4} : new int[] {1, 2, 4}, sizes(rows[i]));
        assertEquals(m.getIDCode(), rows[i][rows[i].length - 1]);
        var entire = decoded(rows[i][rows[i].length - 1]);
        for (int a = 0; a < 4; a++)
          if (entire.getAtomicNo(a) == 6)
            assertEquals(
                marker.equals("@") ? cAtomCIPParityRorM : cAtomCIPParitySorP,
                entire.getAtomCIPParity(a));
        if (first != null)
          for (int j = 0; j < rows[i].length; j++) {
            assertEquals(j + 1 < rows[i].length, rows[i][j].equals(first[i][j]));
          }
      }
      first = rows;
    }
  }

  @Test
  void alkeneStereo() {
    Set<String> ends = new HashSet<>();
    for (String slash : List.of("/", "\\")) {
      var m = model("F/C=C" + slash + "F");
      var rows = getHoseCodes(m, 5, FULL);
      assertArrayEquals(rows[0], rows[3]);
      String id = rows[0][3];
      assertTrue(ends.add(id));
      assertEquals(m.getIDCode(), id);
      var n = decoded(id);
      for (int b = 0; b < n.getBonds(); b++)
        if (n.getBondOrder(b) == 2)
          assertEquals(
              slash.equals("/") ? cBondCIPParityEorP : cBondCIPParityZorM, n.getBondCIPParity(b));
    }
  }

  @Test
  void copiedDrawing() {
    for (String s : List.of("CCO", "F[C@H](Cl)Br", "c1ccccc1"))
      for (int type : new int[] {FULL, CUT}) {
        var m = model(s);
        var copy = new StereoMolecule(m);
        var expected = getHoseCodes(m, 5, type);
        if (PIN)
          assertThrows(ArrayIndexOutOfBoundsException.class, () -> getHoseCodes(copy, 5, type));
        else assertArrayEquals(expected, getHoseCodes(copy, 5, type));
        copy.ensureHelperArrays(cHelperRings);
        assertArrayEquals(expected, getHoseCodes(copy, 5, type));
      }
  }

  @Test
  void deletion() {
    var m = model("CCO");
    m.deleteAtom(2);
    var rows = getHoseCodes(m, 4, FULL);
    assertEquals(PIN ? 3 : 2, rows.length);
    if (PIN) assertArrayEquals(new String[4], rows[2]);
    assertArrayEquals(new int[] {1, 2}, sizes(rows[0]));
    assertArrayEquals(rows[0], rows[1]);
    assertEquals(2, getHoseCodes(m, 4, FULL).length);
  }

  @Test
  void freshAndGrowing() {
    var m = new StereoMolecule();
    m.addAtom(6);
    if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> getHoseCodes(m, 2, FULL));
    else assertEquals(1, getHoseCodes(m, 2, FULL).length);
    m.ensureHelperArrays(cHelperRings);
    m.addAtom(8);
    m.setAtomX(1, 1.5);
    m.addBond(0, 1, cBondTypeSingle);
    if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> getHoseCodes(m, 2, FULL));
    else assertEquals(2, getHoseCodes(m, 2, FULL).length);
    m.ensureHelperArrays(cHelperAll);
    assertArrayEquals(new int[] {1, 2}, sizes(getHoseCodes(m, 2, FULL)[1]));
  }

  @Test
  void ethaneExpansion() {
    var m = model("CC");
    var expected = getHoseCodes(m, 3, CUT);
    assertArrayEquals(new int[] {1, 1, 1}, sizes(expected[0]));
    HydrogenHandler.addImplicitHydrogens(m);
    m.ensureHelperArrays(cHelperAll);
    assertEquals(8, m.getAllAtoms());
    var rows = getHoseCodes(m, 3, CUT);
    for (String[] row : rows)
      assertArrayEquals(PIN ? new int[] {1, 2} : new int[] {1, 1, 1}, sizes(row));
    assertEquals(!PIN, Arrays.deepEquals(expected, rows));
  }

  @Test
  void oneExpandedEnd() {
    var m = model("CCO");
    HydrogenHandler.addImplicitHydrogens(m, 0);
    for (int helper :
        new int[] {cHelperNeighbours, cHelperRings, cHelperParities, cHelperCIP, cHelperAll}) {
      m.ensureHelperArrays(helper);
      assertEquals(3, m.getExplicitHydrogens(0));
      assertEquals(2, m.getImplicitHydrogens(1));
      var row = getHoseCodes(m, 4, CUT)[0];
      assertArrayEquals(PIN ? new int[] {1, 2, 3} : new int[] {1, 1, 1, 1}, sizes(row));
    }
  }

  @Test
  void expandedComparison() {
    for (String s : List.of("CCO", "CC(C)(C)C", "C1OC1", "[2H]CCO", "CC[C@H](O)C")) {
      var m = model(s);
      String id = m.getIDCode();
      var cut = getHoseCodes(m, 6, CUT);
      var full = getHoseCodes(m, 6, FULL);
      HydrogenHandler.addImplicitHydrogens(m);
      m.ensureHelperArrays(cHelperCIP);
      assertEquals(id, m.getIDCode(), s);
      assertArrayEquals(full, getHoseCodes(m, 6, FULL), s);
      assertEquals(!PIN, Arrays.deepEquals(cut, getHoseCodes(m, 6, CUT)), s);
    }
  }

  @Test
  void uncutControls() {
    for (String s : List.of("COC", "C=C", "C#C", "CC(=O)N", "C[CH2+]", "c1ccccc1")) {
      var m = model(s);
      var full = getHoseCodes(m, 6, FULL);
      assertArrayEquals(full, getHoseCodes(m, 6, CUT), s);
      HydrogenHandler.addImplicitHydrogens(m);
      m.ensureHelperArrays(cHelperCIP);
      assertArrayEquals(full, getHoseCodes(m, 6, CUT), s);
    }
  }
}
