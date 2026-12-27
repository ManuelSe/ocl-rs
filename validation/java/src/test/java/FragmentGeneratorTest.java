import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.mcs.*;
import com.actelion.research.chem.properties.complexity.ContainerBitArray.CapacityReachedError;
import com.actelion.research.chem.properties.complexity.IBitArray;
import java.util.*;
import org.junit.jupiter.api.Test;

class FragmentGeneratorTest {
  private static final boolean PIN = true;
  private static final int[][] K4 = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
  private static final String NOT_READY =
      "Fragments have to be generated first. Call generateFragments().";

  // The default constructor eagerly creates eight million entries. Limit only the
  // initial pool here. The pool can grow and the scientific size limits stay intact.
  private static ExhaustiveFragmentGeneratorAtoms atoms() throws ReflectiveOperationException {
    var type = ExhaustiveFragmentGeneratorAtoms.class;
    synchronized (type) {
      var initial = type.getDeclaredField("CAPACITY_FRAGMENTS");
      initial.setAccessible(true);
      int previous = initial.getInt(null);
      try {
        initial.setInt(null, 1024);
        return new ExhaustiveFragmentGeneratorAtoms();
      } finally {
        initial.setInt(null, previous);
      }
    }
  }

  private static StereoMolecule path(int n, int ligand, int helpers) {
    var m = new StereoMolecule();
    for (int i = 0; i < n; i++) {
      m.addAtom(6);
      if (i > 0) m.addBond(i - 1, i, Molecule.cBondTypeSingle);
    }
    if (ligand != 0) m.addBond(0, m.addAtom(ligand), Molecule.cBondTypeSingle);
    m.ensureHelperArrays(helpers);
    return m;
  }

  private static StereoMolecule graph(int bits, boolean reverse, List<int[]> edges) {
    var m = new StereoMolecule();
    for (int i = 0; i < 4; i++) m.addAtom(6);
    for (int i = 0; i < 6; i++) {
      int index = reverse ? 5 - i : i;
      if ((bits & (1 << index)) == 0) continue;
      int[] e = K4[index];
      edges.add(e);
      m.addBond(e[reverse ? 1 : 0], e[reverse ? 0 : 1], Molecule.cBondTypeSingle);
    }
    m.ensureHelperArrays(Molecule.cHelperRings);
    return m;
  }

  // For bond subsets the vertices of the auxiliary graph are edges of the
  // input. Two such vertices are adjacent exactly when the edges meet.
  private static int[] adjacency(List<int[]> edges, boolean bonds) {
    int[] a = new int[bonds ? edges.size() : 4];
    if (!bonds) {
      for (var e : edges) {
        a[e[0]] |= 1 << e[1];
        a[e[1]] |= 1 << e[0];
      }
    } else
      for (int i = 0; i < a.length; i++)
        for (int j = 0; j < i; j++)
          for (int x : edges.get(i))
            for (int y : edges.get(j))
              if (x == y) {
                a[i] |= 1 << j;
                a[j] |= 1 << i;
              }
    return a;
  }

  private static Set<Integer> connected(int[] adjacency, int size, int root) {
    Set<Integer> masks = new HashSet<>();
    for (int subset = 1; subset < 1 << adjacency.length; subset++) {
      if (Integer.bitCount(subset) != size || (root >= 0 && (subset & (1 << root)) == 0)) continue;
      int reached = Integer.lowestOneBit(subset), old;
      do {
        old = reached;
        for (int v = 0; v < adjacency.length; v++)
          if ((reached & (1 << v)) != 0) reached |= adjacency[v] & subset;
      } while (old != reached);
      if (reached == subset) masks.add(subset);
    }
    return masks;
  }

  private static Set<Integer> atomMasks(List<ListWithIntVec> list) {
    Set<Integer> masks = new HashSet<>();
    for (var f : list) {
      int subset = 0;
      for (int j = 0; j < f.size(); j++) {
        assertTrue(f.isBitSet(f.get(j)));
        subset |= 1 << f.get(j);
      }
      assertEquals(f.size(), Integer.bitCount(subset));
      assertTrue(masks.add(subset));
    }
    return masks;
  }

  private static Set<Integer> bondMasks(List<IBitArray> list) {
    Set<Integer> masks = new HashSet<>();
    for (var f : list) {
      int subset = 0;
      for (int i = 0; i < 128; i++)
        if (f.isBitSet(i)) {
          assertTrue(i < 32);
          subset |= 1 << i;
        }
      assertTrue(masks.add(subset));
    }
    return masks;
  }

  @Test
  void allAtomSubsets() throws Exception {
    var g = atoms();
    int count = 0;
    for (int bits = 0; bits < 64; bits++)
      for (boolean reverse : List.of(false, true)) {
        List<int[]> edges = new ArrayList<>();
        var m = graph(bits, reverse, edges);
        int[] a = adjacency(edges, false);
        for (int k = 2; k <= 4; k++) {
          g.set(m, k);
          assertEquals(
              NOT_READY, assertThrowsExactly(RuntimeException.class, () -> g.get(2)).getMessage());
          g.generateFragments();
          for (int j = 2; j <= k; j++) assertEquals(connected(a, j, -1), atomMasks(g.get(j)));
          for (int root = 0; root < 4; root++)
            assertEquals(connected(a, k, root), atomMasks(g.getFragmentsForSingleAtom(root)));
          assertEquals(0, g.getCapacityLimitBreakes());
          count++;
        }
      }
    assertEquals(384, count);
  }

  @Test
  void allBondSubsets() {
    var g = new ExhaustiveFragmentGeneratorBonds(128, 5000);
    assertEquals(4, g.getSizeArrayLIV());
    assertEquals(128, g.getMaximumNumberBondsInMolecule());
    assertTrue(g.getMaximumCapacityBondsInFragment() >= 6);
    int count = 0;
    for (int bits = 0; bits < 64; bits++)
      for (boolean reverse : List.of(false, true)) {
        List<int[]> edges = new ArrayList<>();
        var m = graph(bits, reverse, edges);
        int[] a = adjacency(edges, true);
        if (a.length == 1) continue;
        g.set(m, 6);
        assertEquals(
            NOT_READY,
            assertThrowsExactly(RuntimeException.class, () -> g.getFragments(1)).getMessage());
        for (int root = -1; root < a.length; root++) {
          if (root < 0) g.generateFragmentsAllBonds();
          else g.generateFragmentsForSingleBond(root);
          for (int k = 1; k <= 6; k++)
            assertEquals(connected(a, k, root), bondMasks(g.getFragments(k)));
          assertFalse(g.isCapacityLimitBreakes());
          count++;
        }
      }
    assertEquals(488, count);
  }

  @Test
  void singleton() throws Exception {
    var a = atoms();
    var b = new ExhaustiveFragmentGeneratorBonds(128, 5000);
    for (int n : new int[] {2, 3}) {
      var m = path(n, 0, Molecule.cHelperRings);
      a.set(m, 1);
      for (int i = 0; i < n; i++)
        assertEquals(Set.of(1 << i), atomMasks(a.getFragmentsForSingleAtom(i)));
      a.generateFragments();
      var singles = n == 2 ? Set.of(1, 2) : Set.of(1, 2, 4);
      assertEquals(PIN ? Set.of() : singles, atomMasks(a.get(1)));
      a.set(m, 2);
      a.generateFragments();
      assertEquals(PIN ? Set.of() : singles, atomMasks(a.get(1)));
      b.set(m, n == 2 ? 3 : 1);
      for (int root = -1; root < n - 1; root++) {
        if (root < 0) b.generateFragmentsAllBonds();
        else b.generateFragmentsForSingleBond(root);
        if (PIN)
          assertEquals(
              NOT_READY,
              assertThrowsExactly(RuntimeException.class, () -> b.getFragments(1)).getMessage());
        else
          assertEquals(
              root < 0 ? (n == 2 ? Set.of(1) : Set.of(1, 2)) : Set.of(1 << root),
              bondMasks(b.getFragments(1)));
      }
    }
  }

  @Test
  void hydrogenDomain() throws Exception {
    var a = atoms();
    var b = new ExhaustiveFragmentGeneratorBonds(128, 5000);
    for (int level :
        new int[] {
          Molecule.cHelperNeighbours,
          Molecule.cHelperRings,
          Molecule.cHelperCIP,
          Molecule.cHelperSymmetrySimple
        }) {
      var m = path(3, 1, level);
      assertEquals(3, m.getAtoms());
      assertEquals(4, m.getAllAtoms());
      assertEquals(2, m.getBonds());
      assertEquals(3, m.getAllBonds());
      a.set(m, 2);
      a.generateFragments();
      assertEquals(PIN ? Set.of(3, 6, 9) : Set.of(3, 6), atomMasks(a.get(2)));
      for (var f : a.get(2)) {
        if (f.isBitSet(3)) {
          assertThrowsExactly(
              ArrayIndexOutOfBoundsException.class,
              () -> ExhaustiveFragmentGeneratorAtoms.getIdCodeFromFragment(m, f));
        } else assertNotNull(ExhaustiveFragmentGeneratorAtoms.getIdCodeFromFragment(m, f));
      }
      b.set(m, 2);
      b.generateFragmentsAllBonds();
      assertEquals(PIN ? Set.of(1, 2, 5) : Set.of(1, 2), bondMasks(b.getFragments(1)));
      assertEquals(Set.of(3), bondMasks(b.getFragments(2)));
    }
    var boundary = path(32, 1, Molecule.cHelperCIP);
    a.set(boundary, 2);
    if (PIN) assertThrowsExactly(ArrayIndexOutOfBoundsException.class, a::generateFragments);
    else {
      a.generateFragments();
      assertEquals(31, a.get(2).size());
    }
  }

  @Test
  void isotopes() throws Exception {
    var a = atoms();
    var b = new ExhaustiveFragmentGeneratorBonds(128, 5000);
    Set<String> codes = new HashSet<>();
    for (int z : new int[] {151, 152, 35}) {
      var m = path(3, z, Molecule.cHelperCIP);
      assertEquals(4, m.getAtoms());
      assertEquals(3, m.getBonds());
      a.set(m, 2);
      a.generateFragments();
      assertEquals(Set.of(3, 6, 9), atomMasks(a.get(2)));
      for (var f : a.get(2))
        if (f.isBitSet(3)) {
          var code = ExhaustiveFragmentGeneratorAtoms.getIdCodeFromFragment(m, f);
          assertTrue(codes.add(code));
          var pair = new IDCodeParser(false).getCompactMolecule(code);
          assertEquals(2, pair.getAtoms());
          assertEquals(1, pair.getBonds());
          int ligand = pair.getAtomicNo(0) == 6 ? 1 : 0;
          assertEquals(z == 35 ? 35 : 1, pair.getAtomicNo(ligand));
          assertEquals(z == 35 ? 0 : z - 149, pair.getAtomMass(ligand));
        }
      b.set(m, 2);
      b.generateFragmentsAllBonds();
      assertEquals(Set.of(1, 2, 4), bondMasks(b.getFragments(1)));
      assertEquals(Set.of(3, 5), bondMasks(b.getFragments(2)));
    }
  }

  @Test
  void rootedLifetime() throws Exception {
    var g = atoms();
    g.set(path(3, 0, Molecule.cHelperCIP), 2);
    assertEquals(Set.of(3), atomMasks(g.getFragmentsForSingleAtom(0)));
    assertThrowsExactly(RuntimeException.class, () -> g.get(2));
    g.generateFragments();
    assertEquals(Set.of(3, 6), atomMasks(g.get(2)));
    var first = g.getFragmentsForSingleAtom(0);
    assertEquals(Set.of(3), atomMasks(first));
    var second = g.getFragmentsForSingleAtom(2);
    assertEquals(Set.of(6), atomMasks(second));
    assertEquals(PIN, first == second);
    assertEquals(Set.of(PIN ? 6 : 3), atomMasks(first));
    if (PIN) assertEquals(Set.of(6), atomMasks(g.get(2)));
    else
      assertEquals(
          NOT_READY, assertThrowsExactly(RuntimeException.class, () -> g.get(2)).getMessage());
    g.generateFragments();
    assertEquals(Set.of(3, 6), atomMasks(g.get(2)));
  }

  @Test
  void interruptedGeneration() {
    var b = new ExhaustiveFragmentGeneratorBonds(128, 120);
    b.set(path(63, 0, Molecule.cHelperRings), 2);
    assertEquals(2, b.getMaximumCapacityBondsInFragment());
    b.generateFragmentsForSingleBond(0);
    assertEquals(Set.of(3), bondMasks(b.getFragments(2)));
    assertThrowsExactly(CapacityReachedError.class, b::generateFragmentsAllBonds);
    assertEquals(!PIN, b.isCapacityLimitBreakes());
    if (PIN) assertEquals(58, b.getFragments(2).size());
    else
      assertEquals(
          NOT_READY,
          assertThrowsExactly(RuntimeException.class, () -> b.getFragments(2)).getMessage());
    b.generateFragmentsForSingleBond(1);
    assertFalse(b.isCapacityLimitBreakes());
    assertEquals(Set.of(3, 6), bondMasks(b.getFragments(2)));
    b.set(path(125, 0, Molecule.cHelperRings), 2);
    assertThrowsExactly(CapacityReachedError.class, b::generateFragmentsAllBonds);
    assertEquals(!PIN, b.isCapacityLimitBreakes());
    assertThrowsExactly(RuntimeException.class, () -> b.getFragments(1));
    b.set(path(4, 0, Molecule.cHelperRings), 2);
    assertFalse(b.isCapacityLimitBreakes());
  }

  @Test
  void limits() throws Exception {
    var b = new ExhaustiveFragmentGeneratorBonds(128, 5000);
    b.set(path(129, 0, Molecule.cHelperRings), 2);
    b.generateFragmentsAllBonds();
    assertEquals(128, b.getFragments(1).size());
    assertEquals(127, b.getFragments(2).size());
    boolean[] seen = new boolean[127];
    for (var f : b.getFragments(2)) {
      int last = -1, count = 0;
      for (int i = 0; i < 128; i++)
        if (f.isBitSet(i)) {
          last = i;
          count++;
        }
      assertEquals(2, count);
      assertTrue(f.isBitSet(last) && f.isBitSet(last - 1));
      assertFalse(seen[last - 1]);
      seen[last - 1] = true;
    }
    assertEquals(
        "Maximum number of bonds exceeded.",
        assertThrowsExactly(
                RuntimeException.class, () -> b.set(path(130, 0, Molecule.cHelperRings), 2))
            .getMessage());
    var a = atoms();
    a.set(path(256, 0, Molecule.cHelperRings), 2);
    a.generateFragments();
    assertEquals(255, a.get(2).size());
    assertEquals(
        "Maximum number of atoms exceeded.",
        assertThrowsExactly(
                RuntimeException.class, () -> a.set(path(257, 0, Molecule.cHelperRings), 2))
            .getMessage());
    boolean previous = ExhaustiveFragmentGeneratorBonds.isELUSIVE();
    try {
      ExhaustiveFragmentGeneratorBonds.setELUSIVE(!previous);
      assertEquals(!previous, ExhaustiveFragmentGeneratorBonds.isELUSIVE());
    } finally {
      ExhaustiveFragmentGeneratorBonds.setELUSIVE(previous);
    }
  }
}
