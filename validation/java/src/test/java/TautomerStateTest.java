import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.lang.reflect.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.Isolated;

@Isolated // TautomerHelper's two controls and warning output are process-wide.
class TautomerStateTest {
  private static final boolean PIN = true;

  private static StereoMolecule read(String s) {
    var parser = new SmilesParser();
    parser.setRandomSeed(42);
    var m = Objects.requireNonNull(parser.parseMolecule(s));
    m.ensureHelperArrays(cHelperRings);
    return m;
  }

  private static TautomerHelper limited(String s, int cap, boolean quiet, boolean truncated) {
    var source = read(s);
    var log = new ByteArrayOutputStream();
    PrintStream out = System.out;
    TautomerHelper h;
    try (var capture = new PrintStream(log, true, StandardCharsets.UTF_8)) {
      System.setOut(capture);
      TautomerHelper.setSuppressWarning(quiet);
      TautomerHelper.setMaxTautomers(cap);
      h = new TautomerHelper(source);
    } finally {
      System.setOut(out);
      TautomerHelper.setSuppressWarning(false);
      TautomerHelper.setMaxTautomers(100000);
    }
    String expected =
        truncated && !quiet
            ? "Tautomer count exceeds maximum: " + source.getIDCode() + System.lineSeparator()
            : "";
    assertEquals(expected, log.toString(StandardCharsets.UTF_8));
    return h;
  }

  private static void products(TautomerHelper h, int copies, int expected) {
    var seen = new HashSet<Integer>();
    var out = read("O");
    for (int j = 0; j < expected; j++) {
      assertSame(out, h.getNextTautomer(out));
      assertEquals(3 * copies, out.getAllAtoms());
      int mask = 0;
      for (int i = 0; i < copies; i++) {
        int cc = out.getBondOrder(2 * i), co = out.getBondOrder(2 * i + 1);
        assertTrue((cc == 1 && co == 2) || (cc == 2 && co == 1));
        if (cc == 2) mask |= 1 << i;
      }
      assertTrue(seen.add(mask));
    }
    assertTrue(seen.contains(0));
    assertNull(h.getNextTautomer(out));
    assertNull(h.getNextTautomer(null));
    assertEquals(3 * copies, out.getAllAtoms());
    assertEquals(expected, h.getTautomerCount());
  }

  @Test
  void cap() {
    int[][] observed = {{2, 2, 2}, {3, 3, 3, 4, 4}, {4, 4, 4, 4, 6, 6, 7, 8, 8}};
    for (int copies = 1; copies <= 3; copies++) {
      int total = 1 << copies;
      String s = String.join(".", Collections.nCopies(copies, "CC=O"));
      for (int cap = 1; cap <= total + 1; cap++)
        for (boolean quiet : new boolean[] {false, true}) {
          var h = limited(s, cap, quiet, PIN ? cap <= total : cap < total);
          int expected = PIN ? observed[copies - 1][cap - 1] : Math.min(total, cap);
          assertEquals(expected, h.getTautomerCount());
          assertEquals(PIN ? copies : Math.min(cap - 1, copies), h.getAtomRegionCount());
          products(h, copies, expected);
        }
    }
    assertEquals(1, limited("CCO", 1, false, PIN).getTautomerCount());
    for (String s : List.of("CC=CC=O", "[2H]CC=O", "[3H]CC=O")) {
      var h = limited(s, 1, false, true);
      assertEquals(PIN ? 2 : 1, h.getTautomerCount());
      assertEquals(PIN ? 1 : 0, h.getAtomRegionCount());
      var g = h.createGenericTautomer();
      assertEquals(PIN, g.isFragment());
      if (!PIN) assertEquals(read(s).getIDCode(), g.getIDCode());
    }
  }

  @Test
  void independentComponents() {
    for (int copies = 1; copies <= 5; copies++) {
      int total = 1 << copies;
      var h =
          limited(String.join(".", Collections.nCopies(copies, "CC=O")), total + 1, false, false);
      assertEquals(copies, h.getAtomRegionCount());
      int[] regions = h.getAtomRegionNumbers();
      assertSame(regions, h.getAtomRegionNumbers());
      for (int i = 0; i < 3 * copies; i++) assertEquals(1 + i / 3, regions[i]);
      products(h, copies, total);
    }
  }

  @Test
  void reusableGeneric() {
    for (String s : List.of("CCO", "C[C@H](F)Cl", "[13CH3]O", "[2H]OC", "[Na+].[Cl-]")) {
      var m = read(s);
      int atoms = m.getAllAtoms();
      var h = new TautomerHelper(m);
      assertEquals(1, h.getTautomerCount());
      assertEquals(0, h.getAtomRegionCount());
      var first = h.createGenericTautomer();
      assertNotSame(m, first);
      assertEquals(m.getIDCode(), first.getIDCode());
      assertSame(first, h.getNextTautomer(first));
      assertEquals(PIN ? 0 : atoms, first.getAllAtoms());
      assertEquals(atoms, m.getAllAtoms());
      if (!PIN) assertEquals(m.getIDCode(), first.getIDCode());
      assertNull(h.getNextTautomer(null));
      h = new TautomerHelper(m);
      first = h.createGenericTautomer();
      first.setName("edited");
      var second = h.createGenericTautomer();
      assertEquals(PIN, first == second);
      assertEquals(PIN ? "edited" : null, second.getName());
      assertNull(m.getName());
    }
  }

  private static List<String> labels(StereoMolecule m) {
    var result = new ArrayList<String>();
    for (int a = 0; a < m.getAllAtoms(); a++) {
      String label = m.getAtomCustomLabel(a);
      if (label != null) result.add(label);
    }
    Collections.sort(result);
    return result;
  }

  @Test
  void mobileLabels() {
    for (String s :
        List.of("[2H]CC=O.C=CO[3H]", "[3H]OC=C.[2H]CC=O", "CC(=O)C.[2H]CC=O.[3H]CC=O")) {
      var m = read(s);
      String id = m.getIDCode();
      var h = new TautomerHelper(m);
      var g = h.createGenericTautomer();
      assertTrue(g.isFragment());
      int regions = h.getAtomRegionCount();
      assertEquals(s.startsWith("CC(") ? 3 : 2, regions);
      assertEquals(
          regions == 2 ? List.of("2|0|1", "2|1|0") : List.of("2|0|0", "2|0|1", "2|1|0"), labels(g));
      var other = h.createGenericTautomer();
      assertNotSame(g, other);
      for (int b = 0; b < g.getAllBonds(); b++) {
        assertEquals(cBondTypeSingle, g.getBondType(b));
        assertEquals(cBondTypeSingle | cBondTypeDouble, g.getBondQueryFeatures(b));
      }
      g.clear();
      assertEquals(regions, labels(other).size());
      assertSame(g, h.getNextTautomer(g));
      assertEquals(m.getAllAtoms(), g.getAllAtoms());
      assertEquals(id, m.getIDCode());
    }
  }

  @Test
  void isotopeIndexes() {
    var m = read("[2H]CC=O");
    assertEquals(1, m.getAtomicNo(0));
    var h = new TautomerHelper(m);
    assertArrayEquals(new int[] {1, 1, 1, 0}, h.getAtomRegionNumbers());
    for (int i = 0; i < 2; i++) {
      var out = h.getNextTautomer(null);
      assertEquals(1, out.getAtomicNo(3));
      assertEquals(2, out.getAtomMass(3));
      for (int a = 0; a < 3; a++) assertTrue(out.getAtomicNo(a) > 1);
    }
    assertEquals(1, m.getAtomicNo(0));
  }

  // The member class has package access. Invoke only its public API.
  private static class Orders {
    private final Object value;
    private final Class<?> type;

    Orders(TautomerHelper h, StereoMolecule m) throws ReflectiveOperationException {
      type = Class.forName(TautomerHelper.class.getName() + "$BondOrders");
      var ctor = type.getConstructor(TautomerHelper.class, StereoMolecule.class);
      assertTrue(ctor.trySetAccessible());
      value = ctor.newInstance(h, m);
    }

    private Method method(String name, Class<?>... parameters) throws ReflectiveOperationException {
      var method = type.getMethod(name, parameters);
      assertTrue(method.trySetAccessible());
      return method;
    }

    void set(int bond, int order) throws ReflectiveOperationException {
      method("setBond", int.class, int.class).invoke(value, bond, order);
    }

    void copy(StereoMolecule m) throws ReflectiveOperationException {
      method("copyToTautomer", StereoMolecule.class).invoke(value, m);
    }

    int compare(Orders other) throws ReflectiveOperationException {
      return (Integer) method("compareTo", type).invoke(value, other.value);
    }
  }

  @Test
  void packedOrders() throws ReflectiveOperationException {
    for (int prefix : new int[] {0, 14, 15, 16, 30, 31, 32}) {
      var m = read((prefix == 0 ? "" : "C".repeat(prefix + 1) + ".") + "CC=O");
      var h = new TautomerHelper(m);
      var base = new Orders(h, m);
      var changed = new Orders(h, m);
      assertEquals(0, base.compare(changed));
      changed.set(prefix, 2);
      changed.set(prefix + 1, 1);
      // Signed 32-bit words, 16 two-bit fields per word, compared from the first.
      int sign = prefix % 16 == 14 ? 1 : -1;
      assertEquals(sign, Integer.signum(changed.compare(base)));
      assertEquals(-sign, Integer.signum(base.compare(changed)));
      var copy = m.getCompactCopy();
      changed.copy(copy);
      assertEquals(cBondTypeCross, copy.getBondType(prefix));
      assertEquals(cBondTypeSingle, copy.getBondType(prefix + 1));
      for (int i = 0; i < prefix; i++) assertEquals(cBondTypeSingle, copy.getBondType(i));
      for (int n : new int[] {3, 0, 2, 1}) {
        changed.set(prefix, n);
        changed.copy(copy);
        assertEquals(n, copy.getBondOrder(prefix));
        assertEquals(1, copy.getBondOrder(prefix + 1));
      }
      changed.set(prefix + 1, 2);
      assertEquals(0, base.compare(changed));
      if (prefix > 0) {
        changed.set(prefix - 1, 2);
        changed.copy(copy);
        assertEquals(1, copy.getBondOrder(prefix - 1));
      }
    }
  }

  @Test
  void ringOrder() throws ReflectiveOperationException {
    var m = read("O=C1CCCCC1");
    var h = new TautomerHelper(m);
    var orders = new Orders(h, m);
    orders.set(0, 1);
    orders.set(1, 2);
    var copy = m.getCompactCopy();
    orders.copy(copy);
    assertEquals(cBondTypeSingle, copy.getBondType(0));
    assertEquals(cBondTypeDouble, copy.getBondType(1));
    assertEquals(cBondTypeDouble, m.getBondType(0));
    assertEquals(cBondTypeSingle, m.getBondType(1));
  }
}
