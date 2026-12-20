import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.RingCollection;
import com.actelion.research.chem.StereoMolecule;
import java.util.*;
import org.junit.jupiter.api.Test;

class RingPanelTest {
  private record Edge(int a, int b) {}

  // Route construction and cycle definitions use original indices, independent of OCL.
  private static final class Graph {
    int atoms = 2;
    final List<Edge> edges = new ArrayList<>();
    final List<Set<Integer>> cycles = new ArrayList<>();

    Set<Integer> route(int a, int b, int length) {
      var bonds = new HashSet<Integer>();
      for (int i = 1; i <= length; i++) {
        int next = i == length ? b : atoms++;
        bonds.add(edges.size());
        edges.add(new Edge(a, next));
        a = next;
      }
      return bonds;
    }

    void pair(Set<Integer> left, Set<Integer> right) {
      var ring = new HashSet<>(left);
      ring.addAll(right);
      cycles.add(ring);
    }

    void check(boolean reverse, int omit) {
      var mol = new StereoMolecule();
      for (int i = 0; i < atoms; i++) mol.addAtom(6);
      var input = new ArrayList<>(edges);
      if (reverse) Collections.reverse(input);
      for (var e : input) mol.addBond(atom(e.a, reverse), atom(e.b, reverse), cBondTypeSingle);
      if (omit >= 0) {
        mol.ensureHelperArrays(cHelperRings);
        int index = input.indexOf(edges.get(omit));
        mol.deleteBond(index);
        input.remove(index);
      }
      int[] vertex = new int[atoms];
      int[] bond = new int[input.size()];
      var small = new HashSet<Set<Integer>>();
      for (var cycle : cycles) {
        if (cycle.contains(omit)) continue;
        var ids = new HashSet<Integer>();
        for (int original : cycle) {
          var e = edges.get(original);
          int i = input.indexOf(e);
          ids.add(i);
          update(bond, i, cycle.size());
          update(vertex, atom(e.a, reverse), cycle.size());
          update(vertex, atom(e.b, reverse), cycle.size());
        }
        if (cycle.size() <= 7) small.add(ids);
      }
      var simple = mol.getRingSetSimple();
      checkCollection(simple, small, input, reverse);
      for (int i = 0; i < atoms; i++)
        assertEquals(vertex[i] > 7 ? 0 : vertex[i], simple.getAtomRingSize(i));
      for (int i = 0; i < bond.length; i++)
        assertEquals(bond[i] > 7 ? 0 : bond[i], simple.getBondRingSize(i));
      mol.ensureHelperArrays(cHelperRings);
      checkCollection(mol.getRingSet(), small, input, reverse);
      assertEquals(0, mol.getAromaticRingCount());
      int[] degree = new int[atoms];
      for (int i = 0; i < bond.length; i++) {
        assertEquals(bond[i], mol.getBondRingSize(i));
        assertEquals(bond[i] != 0, mol.isRingBond(i));
        assertEquals(bond[i] != 0 && bond[i] <= 7, mol.isSmallRingBond(i));
        if (bond[i] != 0) {
          degree[atom(input.get(i).a, reverse)]++;
          degree[atom(input.get(i).b, reverse)]++;
        }
      }
      for (int i = 0; i < atoms; i++) {
        assertEquals(vertex[i], mol.getAtomRingSize(i));
        assertEquals(vertex[i] != 0, mol.isRingAtom(i));
        assertEquals(vertex[i] != 0 && vertex[i] <= 7, mol.isSmallRingAtom(i));
        assertEquals(degree[i], mol.getAtomRingBondCount(i));
        checkSystem(mol, i, input, reverse, bond);
      }
    }

    private void checkSystem(
        StereoMolecule mol, int start, List<Edge> input, boolean reverse, int[] sizes) {
      boolean[] vertices = new boolean[atoms];
      boolean[] bonds = new boolean[input.size()];
      mol.findRingSystem(start, true, vertices, bonds);
      assertArrayEquals(new boolean[atoms], vertices);
      assertArrayEquals(new boolean[input.size()], bonds);
      var expectedAtoms = new boolean[atoms];
      var expectedBonds = new boolean[input.size()];
      // In each connected ring system, reach every vertex through cycle edges alone.
      boolean changed;
      do {
        changed = false;
        for (int i = 0; i < input.size(); i++) {
          if (sizes[i] == 0 || expectedBonds[i]) continue;
          int a = atom(input.get(i).a, reverse), b = atom(input.get(i).b, reverse);
          if (start == a || start == b || expectedAtoms[a] || expectedAtoms[b]) {
            expectedAtoms[a] = expectedAtoms[b] = expectedBonds[i] = true;
            changed = true;
          }
        }
      } while (changed);
      mol.findRingSystem(start, false, vertices, bonds);
      assertArrayEquals(expectedAtoms, vertices);
      assertArrayEquals(expectedBonds, bonds);
    }

    // A nonempty connected set of edges of degree two at every used vertex is a simple cycle.
    boolean simpleCycle(Set<Integer> ids) {
      int[] degree = new int[atoms];
      int[] labels = new int[atoms];
      for (int i = 0; i < atoms; i++) labels[i] = i;
      for (int i : ids) {
        var e = edges.get(i);
        if (++degree[e.a] > 2 || ++degree[e.b] > 2) return false;
        int from = labels[e.a], to = labels[e.b];
        for (int j = 0; j < atoms; j++) if (labels[j] == from) labels[j] = to;
      }
      int label = -1;
      for (int i = 0; i < atoms; i++)
        if (degree[i] != 0) {
          if (degree[i] != 2 || (label != -1 && label != labels[i])) return false;
          label = labels[i];
        }
      return label != -1;
    }

    private int atom(int i, boolean reverse) {
      return reverse ? atoms - 1 - i : i;
    }

    private void checkCollection(
        RingCollection rings, Set<Set<Integer>> expected, List<Edge> input, boolean reverse) {
      var actual = new HashSet<Set<Integer>>();
      for (int r = 0; r < rings.getSize(); r++) {
        int[] v = rings.getRingAtoms(r);
        int[] b = rings.getRingBonds(r);
        assertEquals(rings.getRingSize(r), v.length);
        assertEquals(v.length, b.length);
        assertEquals(v[0], Arrays.stream(v).min().orElseThrow());
        assertTrue(v[1] < v[v.length - 1]);
        var ids = new HashSet<Integer>();
        for (int j = 0; j < v.length; j++) {
          assertTrue(ids.add(b[j]));
          var e = input.get(b[j]);
          assertEquals(
              Set.of(atom(e.a, reverse), atom(e.b, reverse)), Set.of(v[j], v[(j + 1) % v.length]));
        }
        assertTrue(actual.add(ids));
      }
      assertEquals(expected, actual);
    }

    private static void update(int[] sizes, int i, int size) {
      if (sizes[i] == 0 || size < sizes[i]) sizes[i] = size;
    }

    void exercise() {
      for (boolean reverse : new boolean[] {false, true}) {
        for (int omit : new int[] {-1, 0}) {
          try {
            check(reverse, omit);
          } catch (AssertionError failure) {
            throw new AssertionError(
                "reverse=" + reverse + ", omit=" + omit + ", input=" + edges, failure);
          }
        }
      }
    }
  }

  @Test
  void fusedAndBridged() {
    for (int a = 1; a <= 9; a++)
      for (int b = Math.max(2, a); b <= 9; b++)
        for (int c = b; c <= 9; c++) {
          var g = new Graph();
          var x = g.route(0, 1, a);
          var y = g.route(0, 1, b);
          var z = g.route(0, 1, c);
          g.pair(x, y);
          g.pair(y, z);
          g.pair(z, x);
          g.exercise();
        }
  }

  @Test
  void spiroLinkedAndDisconnected() {
    for (int a : new int[] {3, 6, 7, 8, 14})
      for (int b : new int[] {4, 7, 8, 18})
        for (int link : new int[] {-1, 0, 1, 3}) {
          var g = new Graph();
          if (link == 0) g.atoms = 1;
          g.cycles.add(g.route(0, 0, a));
          int second = link == 0 ? 0 : 1;
          g.cycles.add(g.route(second, second, b));
          if (link > 0) g.route(0, 1, link);
          g.exercise();
        }
  }

  @Test
  void prismCages() {
    for (int n = 3; n <= 8; n++) {
      var g = new Graph();
      g.atoms = 2 * n;
      for (int i = 0; i < n; i++) {
        int j = (i + 1) % n;
        g.route(i, j, 1);
        g.route(n + i, n + j, 1);
        g.route(i, n + i, 1);
      }
      // One end face and all side faces form an independent cycle basis.
      var basis = new ArrayList<Set<Integer>>();
      var top = new HashSet<Integer>();
      for (int i = 0; i < n; i++) {
        top.add(3 * i);
        basis.add(Set.of(3 * i, 3 * i + 1, 3 * i + 2, 3 * ((i + 1) % n) + 2));
      }
      basis.add(top);
      for (int mask = 1; mask < (1 << basis.size()); mask++) {
        var edges = new HashSet<Integer>();
        for (int bit = 0; bit < basis.size(); bit++)
          if ((mask & (1 << bit)) != 0)
            for (int edge : basis.get(bit)) if (!edges.add(edge)) edges.remove(edge);
        if (g.simpleCycle(edges)) g.cycles.add(edges);
      }
      if (n == 4) {
        int[] counts = new int[9];
        for (var ring : g.cycles) counts[ring.size()]++;
        assertEquals(6, counts[4]);
        assertEquals(16, counts[6]);
        assertEquals(6, counts[8]);
      }
      g.exercise();
    }
  }
}
