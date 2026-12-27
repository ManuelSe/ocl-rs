import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.TorsionDescriptor;
import com.actelion.research.chem.shredder.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ExitGeometryTest {
  private static final boolean PIN = true;
  private static final int SELECT = FragmentGeometry3D.MODE_SELECTED_ATOMS,
      LABEL = FragmentGeometry3D.MODE_FRAGMENT_WITH_EXIT_VECTORS;
  private static final double EPS = 1e-10;

  // Unequal axial lengths remove accidental rotational symmetries.
  private static StereoMolecule axes(int... labels) {
    var m = new StereoMolecule();
    m.addAtom(6);
    m.setAtomSelection(0, true);
    for (int i = 0; i < labels.length; i++) {
      int a = m.addAtom(labels[i]);
      m.addBond(0, a, Molecule.cBondTypeSingle);
      m.getAtomCoordinates(a).set(i == 0 ? 1 : 0, i == 1 ? 2 : 0, i == 2 ? 3 : i == 3 ? -1 : 0);
    }
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    return m;
  }

  private static FragmentGeometry3D selected(int... labels) {
    return new FragmentGeometry3D(axes(labels), SELECT);
  }

  private static void point(Coordinates a, double x, double y, double z) {
    assertArrayEquals(new double[] {x, y, z}, new double[] {a.x, a.y, a.z}, EPS);
  }

  private static void same(Coordinates a, Coordinates b) {
    point(a, b.x, b.y, b.z);
  }

  @Test
  void footprint() {
    var m = axes(6, 8, 7);
    var a = new FragmentGeometry3D(m, SELECT);
    assertEquals(3, a.getExitVectorCount());
    for (int i = 0; i < 3; i++) {
      assertEquals(new int[] {2, 3, 1}[i], a.getExitAtom(i));
      assertEquals(0, a.getRootAtom(i));
      m.setAtomCustomLabel(i + 1, "*");
    }
    var b = new FragmentGeometry3D(m, LABEL);
    assertTrue(a.equals(b));
    assertTrue(a.equals(selected(8, 7, 6)));
    assertFalse(a.equals(selected(8, 8, 6)));
    assertFalse(a.equals(selected(8, 7)));
    point(a.getAlignmentCOG(), 1. / 6, 2. / 6, 3. / 6);
    same(a.getAlignmentCOG(), b.getAlignmentCOG());
    assertEquals(1, a.getPermutationCount());
    for (int i = 0; i < 3; i++) assertEquals(i, a.getPermutedExitVectorIndex(0, i));
  }

  @Test
  void reselect() {
    var m = axes(6, 8, 8);
    var g = new FragmentGeometry3D(m, SELECT);
    assertEquals(2, g.getPermutationCount());
    m.setAtomSelection(3, true);
    g.initMoleculeWithSelection();
    assertEquals(2, g.getExitVectorCount());
    assertEquals(PIN ? 1 : 2, g.getExitAtom(0));
    assertEquals(PIN ? 2 : 1, g.getPermutationCount());
    assertEquals(!PIN, g.equals(new FragmentGeometry3D(m, SELECT)));
    if (PIN) point(g.getAlignmentCOG(), 1. / 6, 2. / 6, 3. / 6);
    else point(g.getAlignmentCOG(), .25, .5, 0);
    m.setAtomSelection(3, false);
    g.initMoleculeWithSelection();
    assertEquals(2, g.getPermutationCount());
    point(g.getAlignmentCOG(), 1. / 6, 2. / 6, 3. / 6);
  }

  @Test
  void selectedHydrogen() {
    var m = axes(1);
    m.setAtomSelection(0, false);
    m.setAtomSelection(1, true);
    for (double sign : new double[] {-1, 1}) {
      m.getAtomCoordinates(0).set(4, 6, 8);
      m.getAtomCoordinates(1).set(4 + sign, 6, 8);
      var g = new FragmentGeometry3D(m, SELECT);
      assertEquals(1, m.getAtomicNo(g.getRootAtom(0)));
      // One pair. Its virtual root is 30% beyond the H position on the C-H ray.
      point(g.getAlignmentCOG(), 4 + sign * (PIN ? .35 : .65), 6, 8);
      point(m.getAtomCoordinates(1), 4 + sign, 6, 8);
    }
  }

  @Test
  void selectedCarbon() {
    var m = axes(1);
    var g = new FragmentGeometry3D(m, SELECT);
    assertEquals(6, m.getAtomicNo(g.getRootAtom(0)));
    point(g.getAlignmentCOG(), .5, 0, 0);
    point(selected(6).getAlignmentCOG(), .5, 0, 0);
  }

  private static void enumerate(
      int[] elements, int[] permutation, int index, int used, Set<String> keys) {
    if (index == elements.length) {
      keys.add(Arrays.toString(permutation));
      return;
    }
    for (int i = 0; i < elements.length; i++)
      if ((used & (1 << i)) == 0 && elements[index] == elements[i]) {
        permutation[index] = i;
        enumerate(elements, permutation, index + 1, used | 1 << i, keys);
      }
  }

  @Test
  void equivalentExits() {
    var direct = selected(6, 7, 8);
    if (PIN) {
      assertThrows(NullPointerException.class, () -> direct.getPermutedExitVectorIndex(0, 0));
      assertThrows(
          NullPointerException.class, () -> direct.alignRootAndExitAtoms(direct, 0, null, EPS));
      assertThrows(
          NullPointerException.class,
          () ->
              direct.hasMatchingExitVectors(
                  direct, axes(6, 7, 8).getAtomCoordinates(), 0, null, 0));
    } else {
      assertEquals(0, direct.getPermutedExitVectorIndex(0, 0));
      assertNotNull(direct.alignRootAndExitAtoms(direct, 0, null, EPS));
      assertTrue(
          direct.hasMatchingExitVectors(direct, axes(6, 7, 8).getAtomCoordinates(), 0, null, 0));
    }
    for (int[] labels :
        List.of(
            new int[] {6, 6},
            new int[] {6, 6, 6},
            new int[] {6, 6, 6, 6},
            new int[] {8, 8, 6, 6},
            new int[] {8, 7, 6, 6})) {
      var g = selected(labels);
      Set<String> all = new HashSet<>(), observed = new HashSet<>();
      enumerate(labels, new int[labels.length], 0, 0, all);
      int count = g.getPermutationCount();
      int runs = 1;
      for (int a : Arrays.stream(labels).distinct().toArray())
        runs *= Arrays.stream(labels).filter(x -> x == a).count();
      assertEquals(PIN ? runs : all.size(), count);
      for (int p = count - 1; p >= 0; p--) {
        int[] row = new int[labels.length];
        for (int i = 0; i < row.length; i++) row[i] = g.getPermutedExitVectorIndex(p, i);
        observed.add(Arrays.toString(row));
      }
      if (PIN) assertEquals(1, observed.size());
      else assertEquals(all, observed);
    }
    var m = axes(6, 6, 8);
    var g = new FragmentGeometry3D(m, SELECT);
    var n = axes(6, 6, 8);
    n.getAtomCoordinates(1).set(0, 2, 0);
    n.getAtomCoordinates(2).set(1, 0, 0);
    var other = new FragmentGeometry3D(n, SELECT);
    int aligned = 0, angles = 0;
    for (int p = 0; p < g.getPermutationCount(); p++) {
      if (g.alignRootAndExitAtoms(other, p, null, EPS) != null) aligned++;
      if (g.hasMatchingExitVectors(other, n.getAtomCoordinates(), p, null, 0)) angles++;
    }
    assertEquals(PIN ? 0 : 1, aligned);
    assertEquals(PIN ? 0 : 1, angles);
  }

  @Test
  void alignment() {
    var a = selected(6, 7, 8);
    var m = axes(6, 7, 8);
    for (var c : m.getAtomCoordinates()) if (c != null) c.set(4 - c.y, 5 + c.x, 6 + c.z);
    var b = new FragmentGeometry3D(m, SELECT);
    assertEquals(1, a.getPermutationCount());
    double[] rmsd = {-1};
    var r = a.alignRootAndExitAtoms(b, 0, rmsd, EPS);
    assertNotNull(r);
    assertEquals(0, rmsd[0], EPS);
    var expected = axes(6, 7, 8);
    for (int i = 0; i < 4; i++) {
      var transformed =
          m.getAtomCoordinates(i).subC(b.getAlignmentCOG()).rotate(r).add(a.getAlignmentCOG());
      same(transformed, expected.getAtomCoordinates(i));
    }
    point(m.getAtomCoordinates(1), 4, 6, 6);
    var reflected = axes(6, 7, 8);
    reflected.getAtomCoordinates(1).set(-1, 0, 0);
    assertNull(a.alignRootAndExitAtoms(new FragmentGeometry3D(reflected, SELECT), 0, rmsd, .01));
    assertTrue(rmsd[0] > .01);
  }

  @Test
  void angles() {
    var m = axes(8, 7, 6);
    var g = new FragmentGeometry3D(m, SELECT);
    assertEquals(1, g.getPermutationCount());
    var n = axes(8, 7, 6);
    n.getAtomCoordinates(2).set(-2, 0, 0);
    n.getAtomCoordinates(3).set(0, 0, -3);
    var h = new FragmentGeometry3D(n, SELECT);
    double[][] degrees = new double[1][];
    assertFalse(g.hasMatchingExitVectors(h, n.getAtomCoordinates(), 0, degrees, 179));
    assertArrayEquals(new double[] {0, 90, 180}, degrees[0], EPS);
    assertTrue(g.hasMatchingExitVectors(h, n.getAtomCoordinates(), 0, null, 180));
  }

  @Test
  void alignmentFunctions() {
    Coordinates[] a = {
      new Coordinates(0, 0, 0),
      new Coordinates(1, 0, 0),
      new Coordinates(0, 2, 0),
      new Coordinates(0, 0, 3)
    };
    Coordinates[] b = {
      new Coordinates(1, 1, 1),
      new Coordinates(1, 1, 2),
      new Coordinates(3, 1, 1),
      new Coordinates(1, 4, 1)
    };
    var x = FragmentGeometry3D.centerOfGravity(a);
    var y = FragmentGeometry3D.centerOfGravity(b);
    point(x, .25, .5, .75);
    point(y, 1.5, 1.75, 1.25);
    var r = FragmentGeometry3D.kabschAlign(a, b, x, y);
    for (int i = 0; i < 4; i++) same(b[i].subC(y).rotate(r).add(x), a[i]);
    point(a[2], 0, 2, 0);
    point(b[2], 3, 1, 1);
  }

  private static StereoMolecule alkane(String s) throws Exception {
    var m = new SmilesParser().parseMolecule(s);
    for (int i = 0; i < m.getAllAtoms(); i++) m.setAtomZ(i, (i % 3) * .25 + .1);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static StereoMolecule decode(Fragment3D f) {
    var m = new IDCodeParser(false).getCompactMolecule(f.getIDCode(), f.getIDCoordinates());
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    var exits = new BitSet();
    for (int a : f.getExitAtoms()) {
      assertFalse(exits.get(a));
      assertEquals("*", m.getAtomCustomLabel(a));
      assertEquals(1, m.getConnAtoms(a));
      exits.set(a);
    }
    for (int i = 0; i < m.getAtoms(); i++)
      assertEquals(exits.get(i), "*".equals(m.getAtomCustomLabel(i)));
    assertEquals(exits.cardinality(), new FragmentGeometry3D(m, LABEL).getExitVectorCount());
    return m;
  }

  private static List<String> sizes(List<Fragment3D> fragments) {
    List<String> result = new ArrayList<>();
    for (var f : fragments) {
      int e = f.getExitAtoms().length;
      result.add((decode(f).getAtoms() - e) + "/" + e);
    }
    Collections.sort(result);
    return result;
  }

  private static Fragmenter3D unrestricted() {
    return new Fragmenter3D(1, 100, 100, 0, 10);
  }

  @Test
  void linearFragments() throws Exception {
    for (int n = 4; n <= 9; n++) {
      // Each terminal ethyl stays together. Each interior carbon is one base fragment.
      List<String> expected = new ArrayList<>();
      for (int i = 0; i < n - 2; i++)
        for (int j = i; j < n - 2; j++) {
          int exits = (i > 0 ? 1 : 0) + (j < n - 3 ? 1 : 0);
          expected.add((j - i + 1 + 2 - exits) + "/" + exits);
        }
      Collections.sort(expected);
      var list = unrestricted().buildFragments(alkane("C".repeat(n)), "chain", false);
      assertEquals(expected, sizes(list));
      for (var f : list) assertEquals("chain", f.getSourceID());
    }
  }

  @Test
  void combinations() throws Exception {
    // Same pentane graph, first atom is internal versus terminal.
    var w = unrestricted();
    var all = sizes(w.buildFragments(alkane("CCCCC"), null, false));
    assertEquals(List.of("1/2", "2/1", "2/1", "3/1", "3/1", "5/0"), all);
    var middle = sizes(w.buildFragments(alkane("C(CC)CC"), null, false));
    assertEquals(PIN ? all.subList(0, 5) : all, middle);
    // Three arms, plus the center with any of 2^3 subsets of arms.
    for (boolean hydrogen : new boolean[] {false, true}) {
      var center = sizes(w.buildFragments(alkane("C(CC)(CC)CC"), null, hydrogen));
      var end = sizes(w.buildFragments(alkane("CCC(CC)CC"), null, hydrogen));
      var expected =
          List.of("1/3", "2/1", "2/1", "2/1", "3/2", "3/2", "3/2", "5/1", "5/1", "5/1", "7/0");
      assertEquals(PIN ? expected.subList(0, 7) : expected, center);
      assertEquals(PIN ? expected.subList(0, 9) : expected, end);
    }
    var exact = new Fragmenter3D(5, 5, 100, 1, 1);
    assertEquals(
        PIN ? 0 : 3, exact.buildFragments(alkane("C(CC)(CC)CC"), "branched", false).size());
  }

  @Test
  void exitLimits() throws Exception {
    assertEquals(
        List.of("5/0"),
        sizes(new Fragmenter3D(1, 5, 100, 0, 0).buildFragments(alkane("CCCCC"), null, false)));
    assertEquals(
        List.of("2/1", "2/1", "3/1", "3/1"),
        sizes(new Fragmenter3D(1, 5, 100, 1, 1).buildFragments(alkane("CCCCC"), null, false)));
    assertEquals(
        List.of("1/2"),
        sizes(new Fragmenter3D(1, 5, 100, 2, 2).buildFragments(alkane("CCCCC"), null, false)));
    assertTrue(
        new Fragmenter3D(1, 5, 100, 3, 3).buildFragments(alkane("CCCCC"), null, false).isEmpty());
  }

  @Test
  void boundsAndReuse() throws Exception {
    var w = new Fragmenter3D(2, 2, 100, 1, 1);
    var m = alkane("CC.CCCCC");
    var rows = w.buildFragments(m, null, false);
    assertEquals(5, m.getAllAtoms());
    assertEquals(List.of("2/1", "2/1"), sizes(rows));
    assertNull(rows.get(0).getSourceID());
    var next = w.buildFragments(alkane("CCC"), "rigid", false);
    assertSame(next, rows);
    assertTrue(rows.isEmpty());
    assertEquals(
        List.of("1/2"),
        sizes(new Fragmenter3D(1, 1, 100, 2, 2).buildFragments(alkane("CCCCC"), null, false)));
    assertEquals(
        List.of("2/1", "2/1"),
        sizes(new Fragmenter3D(1, 4, 0, 0, 2).buildFragments(alkane("CCCC"), null, false)));
    assertEquals(
        List.of("6/0"), sizes(unrestricted().buildFragments(alkane("C1CCCCC1"), null, false)));
  }

  @Test
  void hydrogenCoordinates() throws Exception {
    var w = unrestricted();
    var m = alkane("CCCC");
    var rows = w.buildFragments(m, "butane", true);
    assertEquals(14, m.getAllAtoms());
    assertEquals(3, rows.size());
    for (var f : rows) {
      var q = decode(f);
      assertEquals(f.getExitAtoms().length == 0 ? 10 : 5, q.getAllAtoms() - q.getAtoms());
      for (int i = 0; i < q.getAllAtoms(); i++)
        assertTrue(Double.isFinite(q.getAtomCoordinates(i).distSq()));
    }
    var heavy = w.buildFragments(m, "butane", false);
    assertEquals(4, m.getAllAtoms());
    for (var f : heavy) {
      var q = decode(f);
      assertEquals(q.getAtoms(), q.getAllAtoms());
    }
  }

  private static TorsionDescriptor angle(float radians) {
    return new TorsionDescriptor(new float[] {radians}, new float[] {(float) (2 * Math.PI)}, null);
  }

  @Test
  void typedEquality() {
    var a = new Fragment3D("A", "x", "one", angle(0), new int[] {3});
    var b = new Fragment3D("A", "y", "two", angle(.01f), new int[] {1});
    assertTrue(a.equals(b));
    assertTrue(b.equals(a));
    assertFalse(a.equals(new Fragment3D("B", "x", "one", angle(0), new int[] {3})));
    assertFalse(a.equals(new Fragment3D("A", "x", "one", angle(3), new int[] {3})));
    assertTrue(a.equals(new Fragment3D("A", "x", "one", angle(6.28f), new int[] {3})));
    assertFalse(a.equals((Object) b));
    a.setCoordinates("z");
    assertEquals("z", a.getIDCoordinates());
    assertEquals("one", a.getSourceID());
    assertEquals("A", a.getIDCode());
    assertArrayEquals(new int[] {3}, a.getExitAtoms());
    assertTrue(a.equals(b));
    var rigid = new Fragment3D("A", "x", null, null, new int[0]);
    assertTrue(rigid.equals(new Fragment3D("A", "y", null, null, new int[0])));
  }
}
