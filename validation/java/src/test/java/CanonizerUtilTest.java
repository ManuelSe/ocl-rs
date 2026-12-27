import static com.actelion.research.chem.CanonizerUtil.*;
import static com.actelion.research.chem.CanonizerUtil.IDCODE_TYPE.*;
import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.Isolated;

@Isolated // Only the missing-input test temporarily captures stderr.
class CanonizerUtilTest {
  private static final boolean PIN = true;
  private static final List<IDCODE_TYPE> GENERIC = List.of(TAUTOMER, NOSTEREO_TAUTOMER);
  private static final int[] HELPERS = {
    cHelperNone, cHelperNeighbours, cHelperRings, cHelperParities, cHelperCIP, cHelperSymmetrySimple
  };

  private static StereoMolecule read(String smiles) {
    var parser = new SmilesParser();
    parser.setRandomSeed(42);
    var m = parser.parseMolecule(smiles);
    assertNotNull(m, smiles);
    return m;
  }

  // Compare chemistry using the full IDCode. The long-valued adapters are
  // checked only for agreement on the same input and options.
  private static String code(StereoMolecule m, IDCODE_TYPE mode, boolean largest) {
    String id = getIDCode(m, mode, largest);
    assertNotNull(id, mode.name());
    long general = getHash(m, mode, largest);
    assertEquals(StrongHasher.hash(id), general);
    switch (mode) {
      case NOSTEREO -> assertEquals(general, getNoStereoHash(m, largest));
      case TAUTOMER -> assertEquals(general, getTautomerHash(m, largest));
      case NOSTEREO_TAUTOMER -> assertEquals(general, getNoStereoTautomerHash(m, largest));
      case BACKBONE -> assertEquals(general, getBackboneHash(m, largest));
      case NORMAL -> {}
    }
    assertEquals(id, getIDCode(m, mode, largest));
    return id;
  }

  private static void relation(String a, String b, IDCODE_TYPE... matches) {
    var left = read(a);
    var right = read(b);
    var modes = List.of(matches);
    for (boolean largest : new boolean[] {false, true})
      for (var mode : IDCODE_TYPE.values()) {
        String x = code(left, mode, largest), y = code(right, mode, largest);
        assertEquals(
            modes.contains(mode), x.equals(y), a + " vs " + b + " " + mode + " largest=" + largest);
      }
  }

  @Test
  void identityModes() {
    relation("CCO", "OCC", IDCODE_TYPE.values());
    relation("C[C@H](F)Cl", "C[C@@H](F)Cl", NOSTEREO, BACKBONE, NOSTEREO_TAUTOMER);
    relation("F/C=C/F", "F/C=C\\F", NOSTEREO, BACKBONE, NOSTEREO_TAUTOMER);
    relation("CC=O", "C=CO", BACKBONE, TAUTOMER, NOSTEREO_TAUTOMER);
    relation("CC(C)=O", "C=C(C)O", BACKBONE, TAUTOMER, NOSTEREO_TAUTOMER);
    relation("CC=O", "CCO", BACKBONE);
    relation("CC#N", "CCN", BACKBONE);
    relation("c1ccccc1", "C1CCCCC1", BACKBONE);
    relation("COC", "CCO");
    relation("CCC", "CCN");
    relation("[13CH3]CO", "CCO");
    relation("[2H]CC=O", "[3H]CC=O");
    relation("[2H]CC=O", "[2H]OC=C", TAUTOMER, NOSTEREO_TAUTOMER);
    relation("F[C@H](Cl)CCC=O", "F[C@@H](Cl)CCC=O", NOSTEREO, BACKBONE, NOSTEREO_TAUTOMER);
    relation("F[C@H](Cl)CCC=O", "F[C@H](Cl)CC=CO", BACKBONE, TAUTOMER, NOSTEREO_TAUTOMER);
    relation("F[C@H](Cl)CCC=O", "F[C@@H](Cl)CC=CO", BACKBONE, NOSTEREO_TAUTOMER);
    relation("F[C@H](Cl)C=O", "F[C@@H](Cl)C=O", NOSTEREO, BACKBONE, TAUTOMER, NOSTEREO_TAUTOMER);
  }

  @Test
  void fragmentSelection() {
    for (String[] row :
        new String[][] {
          {"CCN", "CC[NH3+].[Cl-]", "[Cl-].CC[NH3+]"},
          {"CC(=O)O", "CC(=O)[O-].[Na+]", "[Na+].CC(=O)[O-]"},
          {"F[C@H](Cl)CC", "F[C@H](Cl)CC.O", "O.F[C@H](Cl)CC"}
        }) {
      for (var mode : IDCODE_TYPE.values()) {
        var parent = read(row[0]);
        var mixture = read(row[1]);
        var reversed = read(row[2]);
        String all = code(mixture, mode, false);
        assertEquals(all, code(reversed, mode, false));
        assertNotEquals(all, code(parent, mode, false));
        assertEquals(code(parent, mode, false), code(mixture, mode, true));
        assertEquals(code(parent, mode, false), code(reversed, mode, true));
        assertEquals(all, code(mixture, mode, false));
        assertEquals(parent.getAllAtoms() + 1, mixture.getAllAtoms());
      }
    }
  }

  private static List<Number> snapshot(StereoMolecule m) {
    List<Number> state = new ArrayList<>();
    for (int a = 0; a < m.getAllAtoms(); a++)
      state.addAll(
          List.of(
              m.getAtomicNo(a),
              m.getAtomMass(a),
              m.getAtomCharge(a),
              m.getAtomMapNo(a),
              m.getAtomX(a),
              m.getAtomY(a),
              m.getAtomZ(a)));
    for (int b = 0; b < m.getAllBonds(); b++)
      state.addAll(
          List.of(
              m.getBondAtom(0, b),
              m.getBondAtom(1, b),
              m.getBondType(b),
              m.getBondQueryFeatures(b)));
    return state;
  }

  @Test
  void helperAndAliasControls() {
    assertNotNull(new CanonizerUtil());
    assertNotNull(new StrongHasher());
    for (var mode : IDCODE_TYPE.values()) {
      assertSame(mode, IDCODE_TYPE.valueOf(mode.name()));
      for (String smiles : List.of("F[C@H](Cl)CCC=O", "[2H]CC=O", "F/C=C/F", "CC[NH3+].[Cl-]")) {
        var original = read(smiles);
        for (boolean largest : new boolean[] {false, true}) {
          String expected = code(original, mode, largest);
          for (int helper : HELPERS) {
            var m = read(smiles);
            m.setAtomMapNo(0, 17, false);
            m.invalidateHelperArrays(cHelperAll);
            if (helper != cHelperNone) m.ensureHelperArrays(helper);
            var before = snapshot(m);
            assertEquals(expected, code(m, mode, largest));
            assertEquals(before, snapshot(m));
          }
        }
      }
    }
    // StructureSearch uses coordinate-free IDCodes for these three modes.
    for (var mode : List.of(NOSTEREO, BACKBONE, NOSTEREO_TAUTOMER)) {
      for (String s : List.of("C[C@H](F)Cl", "F/C=C/F", "CC=O")) {
        var m = read(s);
        var decoded = new IDCodeParser(false).getCompactMolecule(code(m, NORMAL, false));
        assertEquals(code(m, mode, false), code(decoded, mode, false));
      }
    }
  }

  private static List<String> labels(String id, int expectedBonds) {
    var m = new IDCodeParser(false).getCompactMolecule(id);
    assertTrue(m.isFragment());
    List<String> out = new ArrayList<>();
    for (int i = 0; i < m.getAllAtoms(); i++) {
      if (m.getAtomCustomLabel(i) != null) out.add(m.getAtomCustomLabel(i));
    }
    Collections.sort(out);
    assertEquals(expectedBonds, m.getAllBonds());
    for (int b = 0; b < m.getAllBonds(); b++) {
      assertEquals(1, m.getBondOrder(b));
      assertEquals(cBondTypeSingle | cBondTypeDouble, m.getBondQueryFeatures(b));
    }
    return out;
  }

  @Test
  void regionControls() {
    for (var mode : GENERIC) {
      for (String s : List.of("CC=O", "O=CC", "C=CO", "OC=C"))
        assertEquals(List.of("2|0|0"), labels(code(read(s), mode, false), 2));
      assertEquals(List.of("2|0|0"), labels(code(read("CC(C)=O"), mode, false), 3));
      assertEquals(List.of("2|2|0"), labels(code(read("[2H]C([2H])C=O"), mode, false), 2));
      assertEquals(List.of("2|1|1"), labels(code(read("[2H]C([3H])C=O"), mode, false), 2));
      assertEquals(
          List.of("2|0|1", "2|1|0"), labels(code(read("[2H]CC=O.[3H]CC=O"), mode, false), 4));
    }
    var helper = new TautomerHelper(read("CC=O.CC=O"));
    assertEquals(2, helper.getAtomRegionCount());
    assertEquals(4, helper.getTautomerCount());
    int[] regions = helper.getAtomRegionNumbers();
    for (int i = 0; i < 6; i++)
      for (int j = 0; j < 6; j++) assertEquals(i / 3 == j / 3, regions[i] == regions[j]);
  }

  @Test
  void triplePi() {
    for (String isotope : List.of("", "[2H]", "[3H]")) {
      String counts = isotope.isEmpty() ? "|0|0" : isotope.equals("[2H]") ? "|1|0" : "|0|1";
      for (var mode : GENERIC)
        for (boolean largest : new boolean[] {false, true}) {
          String nitrile = code(read(isotope + "CC#N"), mode, largest);
          String ketenimine = code(read(isotope + "C=C=N"), mode, largest);
          assertEquals(List.of((PIN ? "0" : "4") + counts), labels(nitrile, 2));
          assertEquals(List.of("4" + counts), labels(ketenimine, 2));
          assertEquals(!PIN, nitrile.equals(ketenimine));
        }
    }
    for (var mode : GENERIC) {
      assertEquals(List.of((PIN ? "0" : "4") + "|0|0"), labels(code(read("N#CC"), mode, false), 2));
      assertEquals(List.of("2|0|0"), labels(code(read("CC=N"), mode, false), 2));
    }
  }

  private static List<StereoMolecule> forms(String s, boolean reuse) {
    var h = new TautomerHelper(read(s));
    var list = new ArrayList<StereoMolecule>();
    var target = reuse ? new StereoMolecule() : null;
    while (true) {
      var form = h.getNextTautomer(target);
      if (form == null) break;
      if (reuse) assertSame(target, form);
      list.add(form.getCompactCopy());
    }
    assertEquals(h.getTautomerCount(), list.size());
    return list;
  }

  private static int attachedOrder(StereoMolecule m, int z) {
    for (int i = 0; i < m.getAllAtoms(); i++)
      if (m.getAtomicNo(i) == z)
        for (int b = 0; b < m.getAllBonds(); b++)
          for (int j = 0; j < 2; j++)
            if (m.getBondAtom(j, b) == i && m.getAtomicNo(m.getBondAtom(1 - j, b)) > 1)
              return m.getBondOrder(b);
    throw new AssertionError();
  }

  private static int countMass(StereoMolecule m, int mass) {
    int count = 0;
    for (int a = 0; a < m.getAllAtoms(); a++)
      if (m.getAtomicNo(a) == 1 && m.getAtomMass(a) == mass) count++;
    return count;
  }

  @Test
  void reverseTransfer() {
    for (boolean reuse : new boolean[] {false, true}) {
      for (String s :
          List.of("C#CO", "C=C=O", "CC#CO", "CC=C=O", "C#CS", "C=C=S", "NC#C", "C=C=N", "CC#N")) {
        int z = s.contains("O") ? 8 : s.contains("S") ? 16 : 7;
        var expected = new TreeSet<>(List.of(1, 2));
        if (z == 7) expected.add(3);
        if (PIN && Set.of("C=C=O", "CC=C=O", "C=C=S", "C=C=N", "CC#N").contains(s))
          expected.remove(1);
        var products = forms(s, reuse);
        var actual = new TreeSet<Integer>();
        for (var m : products) {
          assertTrue(actual.add(attachedOrder(m, z)));
          int pi = 0;
          for (int b = 0; b < m.getAllBonds(); b++) pi += 2 * (m.getBondOrder(b) - 1);
          assertEquals(4, pi);
        }
        assertEquals(expected, actual, s);
      }
      for (String s : List.of("[2H]N([2H])C#C", "[3H]N([3H])C#C", "[2H]N([3H])C#C")) {
        var products = forms(s, reuse);
        assertEquals(3, products.size());
        for (var m : products) {
          boolean nitrile = attachedOrder(m, 7) == 3;
          int d = s.contains("[2H]") ? (s.contains("[3H]") ? 1 : 2) : 0;
          int t = 2 - d;
          assertEquals(PIN && nitrile && d == 2 ? 1 : d, countMass(m, 2));
          assertEquals(PIN && nitrile && t == 2 ? 1 : t, countMass(m, 3));
        }
      }
      for (String s : List.of("N#CC([2H])(C)C", "N#CC(C)C")) {
        var products = forms(s, reuse);
        assertEquals(2, products.size());
        for (var m : products) assertTrue(attachedOrder(m, 7) >= 2);
      }
      assertEquals(1, forms("O=C=C(C)C", reuse).size());
      assertEquals(1, forms("C=C=C", reuse).size());
      // Reversing the carbon transfer exposes an oxygen donor. A fifth
      // product would require a triple bond to neutral oxygen.
      for (String chain : List.of("N#CCO", "N=C=CO"))
        for (String suffix : List.of("", "[2H]", "[3H]")) {
          var products = forms(chain + suffix, reuse);
          var ends = new TreeSet<Integer>();
          for (var m : products) {
            assertTrue(ends.add(10 * attachedOrder(m, 7) + attachedOrder(m, 8)));
            assertEquals(suffix.isEmpty() ? 3 : 2, m.getImplicitHydrogens());
            assertEquals(suffix.equals("[2H]") ? 1 : 0, countMass(m, 2));
            assertEquals(suffix.equals("[3H]") ? 1 : 0, countMass(m, 3));
          }
          assertEquals(PIN ? Set.of(31, 21) : Set.of(31, 21, 11, 12), ends);
        }
      if (!PIN) {
        var allD = forms("[2H]C([2H])([2H])C#N", reuse);
        assertEquals(3, allD.size());
        for (var m : allD) assertEquals(3, countMass(m, 2));
      }
    }
  }

  private static void sulfurInventory(boolean reuse) {
    // Ordinary H in each input, excluding the single D or T bound to sulfur.
    var cases = Map.of("SC=C", 3, "SC=N", 2, "SC(N)=O", 2, "SC#C", 1, "SC#N", 0);
    for (var entry : new TreeMap<>(cases).entrySet())
      for (int mass : new int[] {2, 3}) {
        String base = entry.getKey();
        String input = "[" + mass + "H]" + base;
        var products = forms(input, reuse);
        assertEquals(base.equals("SC(N)=O") || PIN && base.contains("#") ? 3 : 2, products.size());
        for (var m : products) {
          int order = attachedOrder(m, 16);
          if (!PIN) assertTrue(order <= 2);
          assertEquals(1, countMass(m, mass));
          assertEquals(
              entry.getValue() + (PIN && order > 1 ? 2 : 0), m.getImplicitHydrogens(), input);
        }

        // Query fragments can have no implicit H. Explicit isotopes must
        // still be restored when there is an available valence.
        if (base.equals("SC=C")) {
          var q = read(input);
          q.setFragment(true);
          var h = new TautomerHelper(q);
          assertEquals(2, h.getTautomerCount());
          for (int i = 0; i < 2; i++) assertEquals(1, countMass(h.getNextTautomer(null), mass));
          assertNull(h.getNextTautomer(null));
        }
      }
  }

  @Test
  void singleDonation() {
    for (boolean reuse : new boolean[] {false, true}) {
      sulfurInventory(reuse);
      for (String base : List.of("OC#C", "OC#N")) {
        for (String prefix : List.of("", "[2H]", "[3H]")) {
          var products = forms(prefix + base, reuse);
          boolean excess = PIN && !prefix.isEmpty();
          assertEquals(excess ? 3 : 2, products.size());
          var orders = new TreeSet<Integer>();
          for (var m : products) {
            assertTrue(orders.add(attachedOrder(m, 8)));
            assertEquals(prefix.equals("[2H]") ? 1 : 0, countMass(m, 2));
            assertEquals(prefix.equals("[3H]") ? 1 : 0, countMass(m, 3));
            for (int i = 0; i < m.getAllAtoms(); i++) assertEquals(0, m.getAtomCharge(i));
          }
          assertEquals(excess ? Set.of(1, 2, 3) : Set.of(1, 2), orders);
        }
      }
    }
  }

  private static StereoMolecule tetra(int sign, int helper, boolean aldehyde) {
    var m = read(aldehyde ? "FC(Cl)(Br)CCC=O" : "FC(Cl)(Br)I");
    m.getAtomCoordinates(1).set(0, 0, 0);
    m.getAtomCoordinates(0).set(1, 1, sign);
    m.getAtomCoordinates(2).set(-1, -1, sign);
    m.getAtomCoordinates(3).set(-1, 1, -sign);
    m.getAtomCoordinates(4).set(1, -1, -sign);
    if (aldehyde) {
      m.getAtomCoordinates(5).set(2.5, -1, -sign);
      m.getAtomCoordinates(6).set(3.25, -2.3, -sign);
      m.getAtomCoordinates(7).set(4.45, -2.3, -sign);
    }
    m.invalidateHelperArrays(cHelperAll);
    if (helper != cHelperNone) m.ensureHelperArrays(helper);
    return m;
  }

  @Test
  void spatialStereo() {
    for (var mode : IDCODE_TYPE.values()) {
      String left = code(tetra(1, cHelperCIP, true), mode, false);
      String right = code(tetra(-1, cHelperCIP, true), mode, false);
      assertEquals(!PIN && mode != NORMAL && mode != TAUTOMER, left.equals(right));
      if (GENERIC.contains(mode)) {
        var m = new IDCodeParser(false).getCompactMolecule(left);
        int labels = 0;
        for (int a = 0; a < m.getAllAtoms(); a++)
          if ("2|0|0".equals(m.getAtomCustomLabel(a))) labels++;
        assertEquals(1, labels);
      }
    }
    for (int helper : HELPERS)
      for (boolean largest : new boolean[] {false, true})
        for (var mode : IDCODE_TYPE.values()) {
          var left = tetra(1, helper, false);
          var right = tetra(-1, helper, false);
          var before = snapshot(left);
          String x = code(left, mode, largest), y = code(right, mode, largest);
          boolean stereo = mode == NORMAL || mode == TAUTOMER;
          assertEquals(!PIN && !stereo, x.equals(y), mode.name());
          var r = new IDCodeParser(false).getCompactMolecule(x);
          int parity = 0;
          for (int atom = 0; atom < r.getAllAtoms(); atom++)
            if (r.getAtomicNo(atom) == 6) parity = r.getAtomParity(atom);
          if (PIN || stereo) assertTrue(parity == cAtomParity1 || parity == cAtomParity2);
          else {
            assertEquals(cAtomParityNone, parity);
            assertEquals(code(read("FC(Cl)(Br)I"), mode, largest), x);
          }
          assertEquals(before, snapshot(left));
        }
  }

  @Test
  void missingInput() {
    var warnings = new ByteArrayOutputStream();
    var saved = System.err;
    try (var capture = new PrintStream(warnings)) {
      System.setErr(capture);
      for (boolean largest : new boolean[] {false, true}) {
        for (var mode : IDCODE_TYPE.values()) {
          assertNull(getIDCode(null, mode, largest));
          assertEquals(0, getHash(null, mode, largest));
        }
        assertEquals(0, getBackboneHash(null, largest));
        assertEquals(0, getTautomerHash(null, largest));
        assertEquals(0, getNoStereoTautomerHash(null, largest));
        assertEquals(0, getNoStereoHash(null, largest));
      }
    } finally {
      System.setErr(saved);
    }
    assertTrue(warnings.toString().contains("WARN:"));
    assertThrows(NullPointerException.class, () -> getIDCode(new StereoMolecule(), null, false));
  }
}
