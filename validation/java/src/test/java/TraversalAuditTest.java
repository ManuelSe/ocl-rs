import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.StereoMolecule;
import java.util.Arrays;
import org.junit.jupiter.api.Test;

class TraversalAuditTest {
  private static final boolean PIN = true;
  private static final int INF = 99;
  private static final int[] LEVELS = {
      cHelperNone, cHelperNeighbours, cHelperRings, cHelperParities, cHelperCIP,
      cHelperSymmetrySimple, cHelperSymmetryStereoHeterotopicity
  };

  // One bit per unordered vertex pair, in increasing lexicographic order.
  private static final class Graph {
    final StereoMolecule mol = new StereoMolecule();
    final int[][] edge;
    final int n;
    int bonds;

    Graph(int n, int code) {
      this.n = n;
      edge = new int[n][n];
      for (int i = 0; i < n; i++) {
        assertEquals(i, mol.addAtom(6));
        Arrays.fill(edge[i], -1);
      }
      for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
          if ((code & 1) != 0) {
            edge[i][j] = edge[j][i] = bonds;
            assertEquals(bonds++, mol.addBond(i, j, cBondTypeSingle));
          }
          code >>>= 1;
        }
      }
    }

    // Floyd-Warshall allows excluded vertices as endpoints but never as intermediates.
    int[][] distances(int blockedAtoms, int blockedBonds) {
      int[][] d = new int[n][n];
      for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
          int b = edge[i][j];
          d[i][j] = i == j ? 0 : b >= 0 && (blockedBonds & 1 << b) == 0 ? 1 : INF;
        }
      }
      for (int k = 0; k < n; k++) {
        if ((blockedAtoms & 1 << k) != 0) continue;
        for (int i = 0; i < n; i++)
          for (int j = 0; j < n; j++)
            d[i][j] = Math.min(d[i][j], d[i][k] + d[k][j]);
      }
      return d;
    }

    void route(int from, int to, int length, int limit, boolean[] atoms, boolean[] edges) {
      int[] path = new int[limit + 1];
      Arrays.fill(path, -1);
      int expected = length <= limit ? length : -1;
      if (edges == null) assertEquals(expected, mol.getPathLength(from, to, limit, atoms));
      int actual = atoms == null
          ? mol.getPath(path, from, to, limit, edges)
          : mol.getPath(path, from, to, limit, atoms, edges);
      assertEquals(expected, actual);
      if (actual == -1) return;
      assertEquals(from, path[0]);
      assertEquals(to, path[actual]);
      int[] links = new int[actual];
      Arrays.fill(links, -1);
      mol.getPathBonds(path, links, actual);
      for (int i = 0; i < actual; i++) {
        int b = edge[path[i]][path[i + 1]];
        assertTrue(b >= 0);
        assertEquals(b, links[i]);
        if (edges != null && b < edges.length) assertFalse(edges[b]);
        if (i > 0 && atoms != null && path[i] < atoms.length) assertFalse(atoms[path[i]]);
      }
    }
  }

  private static boolean[] flags(int value, int size) {
    boolean[] out = new boolean[size];
    for (int i = 0; i < size; i++) out[i] = (value & 1 << i) != 0;
    return out;
  }

  @Test void shortestPaths() {
    int graphs = 0;
    for (int n = 1; n <= 5; n++) {
      for (int code = 0; code < 1 << (n * (n - 1) / 2); code++) {
        Graph g = new Graph(n, code);
        int[][] d = g.distances(0, 0);
        float[] averages = g.mol.getAverageTopologicalAtomDistance();
        assertEquals(n, averages.length);
        for (int i = 0; i < n; i++) {
          int sum = 0, peers = 0;
          for (int j = 0; j < n; j++) {
            boolean connected = d[i][j] < INF;
            assertEquals(connected, g.mol.shareSameFragment(i, j));
            assertEquals(connected ? d[i][j] : -1, g.mol.getPathLength(i, j));
            g.route(i, j, d[i][j], connected ? d[i][j] : n - 1, null, null);
            if (connected && i != j) {
              g.route(i, j, d[i][j], d[i][j] - 1, null, null);
              peers++;
              sum += d[i][j];
            }
          }
          if (peers == 0) assertTrue(Float.isNaN(averages[i]));
          else assertEquals((float) sum / peers, averages[i]);
        }
        graphs++;
      }
    }
    assertEquals(1099, graphs);
  }

  @Test void simultaneousExclusions() {
    int pairs = 0;
    for (int code = 0; code < 64; code++) {
      Graph g = new Graph(4, code);
      for (int cut = 0; cut < 1 << g.bonds; cut++) {
        for (int mask = 0; mask < 16; mask++) {
          int[][] d = g.distances(mask, cut);
          boolean[] atoms = flags(mask, 4);
          boolean[] edges = flags(cut, g.bonds);
          for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 4; j++) {
              g.route(i, j, d[i][j], 3, atoms, edges);
              if (cut == 0) g.route(i, j, d[i][j], 3, atoms, null);
              if (mask == 0) g.route(i, j, d[i][j], 3, null, edges);
              pairs++;
            }
          }
          assertArrayEquals(flags(mask, 4), atoms);
          assertArrayEquals(flags(cut, g.bonds), edges);
        }
      }
    }
    assertEquals(186624, pairs);
    Graph g = new Graph(4, 63);
    g.route(0, 1, 2, 2, null, new boolean[] {true});
    g.route(0, 1, 2, 2, new boolean[] {true, true, true}, new boolean[] {true});
  }

  @Test void markedFragments() {
    for (int code = 0; code < 1024; code++) {
      Graph g = new Graph(5, code);
      for (int mask = 0; mask < 32; mask++) {
        boolean[] active = flags(mask, 5);
        int[][] d = g.distances(~mask, 0);
        int[] expected = new int[5];
        Arrays.fill(expected, -1);
        int count = 0;
        for (int i = 0; i < 5; i++) {
          g.mol.setAtomMarker(i, active[i]);
          if (active[i] && expected[i] == -1) {
            for (int j = i; j < 5; j++)
              if (active[j] && d[i][j] < INF) expected[j] = count;
            count++;
          }
        }
        int[] actual = new int[5];
        assertEquals(count, g.mol.getFragmentNumbers(actual, true, false));
        assertArrayEquals(expected, actual);
        for (int i = 0; i < 5; i++) assertEquals(active[i], g.mol.isMarkedAtom(i));
      }
    }
  }

  @Test void substituents() {
    int oriented = 0;
    for (int code = 0; code < 64; code++) {
      Graph g = new Graph(4, code);
      for (int core = 0; core < 4; core++) {
        for (int first = 0; first < 4; first++) {
          int b = g.edge[core][first];
          if (b < 0) continue;
          oriented++;
          int[] d = g.distances(0, 1 << b)[first];
          boolean[] member = new boolean[4];
          Arrays.fill(member, true);
          int[] map = new int[4];
          var dst = new StereoMolecule();
          dst.addAtom(8);
          int expected = d[core] < INF ? -1 : (int) Arrays.stream(d).filter(x -> x < INF).count();
          assertEquals(expected, g.mol.getSubstituentSize(core, first));
          assertEquals(expected, g.mol.getSubstituent(core, first, null, null, null));
          assertEquals(expected, g.mol.getSubstituent(core, first, member, dst, map));
          assertEquals(expected + 1, dst.getAllAtoms());
          if (expected == -1) continue;
          assertEquals(0, dst.getAtomicNo(map[core]));
          dst.ensureHelperArrays(cHelperNeighbours);
          for (int i = 0; i < 4; i++) {
            assertEquals(d[i] < INF, member[i]);
            if (i != core && !member[i]) assertEquals(-1, map[i]);
            if (member[i]) {
              assertEquals(6, dst.getAtomicNo(map[i]));
              for (int j = 0; j < 4; j++)
                if (member[j] || j == core)
                  assertEquals(g.edge[i][j] >= 0, dst.getBond(map[i], map[j]) >= 0);
            }
          }
        }
      }
    }
    assertEquals(384, oriented);
  }

  private static StereoMolecule ligand(boolean reverse, int level) {
    var m = new StereoMolecule();
    m.addAtom(7);
    m.addAtom(26);
    m.addBond(reverse ? 1 : 0, reverse ? 0 : 1);
    assertEquals(cBondTypeMetalLigand, m.getBondType(0));
    if (level != cHelperNone) m.ensureHelperArrays(level);
    return m;
  }

  @Test void crossingMetalBond() {
    for (int level : LEVELS) {
      for (boolean reverse : new boolean[] {false, true}) {
        for (int root = 0; root < 2; root++) {
          for (int mode = 0; mode < 3; mode++) {
            var m = ligand(reverse, level);
            var dst = new StereoMolecule();
            if (mode == 1) dst.addAtom(18);
            int[] map = mode == 2 ? new int[] {-1, -1} : null;
            dst.addFragment(m, root, map);
            int start = mode == 1 ? 1 : 0;
            assertEquals(1 + start, dst.getAllAtoms());
            assertEquals(root == 0 ? 7 : 26, dst.getAtomicNo(start));
            boolean outgoing = root == (reverse ? 1 : 0);
            if (PIN && outgoing) {
              assertEquals(1, dst.getAllBonds());
              assertEquals(start, dst.getBondAtom(0, 0));
              assertEquals(mode == 2 ? -1 : 0, dst.getBondAtom(1, 0));
            } else {
              assertEquals(0, dst.getAllBonds());
            }
            assertEquals(1, m.getAllBonds());
          }
        }
      }
    }
    GraphRootFragmentTest.crossingMetalEdge(PIN);
  }
  @Test void fragmentCopyControl() {
    for (int code = 0; code < 64; code++) {
      Graph g = new Graph(4, code);
      int[][] d = g.distances(0, 0);
      for (int root = 0; root < 4; root++) {
        var dst = new StereoMolecule();
        dst.addAtom(18);
        for (int i = 0; i < 4; i++) g.mol.setAtomMapNo(i, 4 + i, false);
        int[] map = new int[4];
        dst.addFragment(g.mol, root, map);
        dst.ensureHelperArrays(cHelperNeighbours);
        assertEquals(1, map[root]);
        assertEquals(0, dst.getAllConnAtoms(0));
        int size = 0, links = 0;
        for (int i = 0; i < 4; i++) {
          if (d[root][i] == INF) continue;
          size++;
          assertEquals(4 + i, dst.getAtomMapNo(map[i]));
          for (int j = 0; j < 4; j++) {
            if (d[root][j] == INF) continue;
            if (d[root][i] < d[root][j]) assertTrue(map[i] < map[j]);
            if (g.edge[i][j] >= 0 && i < j) {
              links++;
              assertTrue(dst.getBond(map[i], map[j]) >= 0);
            }
          }
        }
        assertEquals(size + 1, dst.getAllAtoms());
        assertEquals(links, dst.getAllBonds());
      }
    }
    // A zero-order edge inside the copied set still belongs in the result.
    var m = new StereoMolecule();
    for (int i = 0; i < 3; i++) m.addAtom(6);
    m.addBond(0, 1, cBondTypeSingle);
    m.addBond(1, 2, cBondTypeSingle);
    m.addBond(2, 0, cBondTypeMetalLigand);
    var dst = new StereoMolecule();
    dst.addFragment(m, 0, null);
    assertEquals(3, dst.getAllAtoms());
    assertEquals(3, dst.getAllBonds());
    assertEquals(cBondTypeMetalLigand, dst.getBondType(2));
  }

  @Test void reusedFragmentMask() {
    for (int level : LEVELS) {
      var m = new StereoMolecule();
      m.addAtom(6);
      m.addAtom(6);
      m.addAtom(8);
      m.addBond(0, 1);
      if (level != cHelperNone) m.ensureHelperArrays(level);
      boolean[] mask = {false, false, false, true};
      assertEquals(2, m.getFragmentAtoms(0, false, mask));
      assertArrayEquals(new boolean[] {true, true, false, true}, mask);
      assertEquals(PIN ? 1 : 2, m.getFragmentAtoms(0, false, mask));
      assertEquals(1, m.getFragmentAtoms(2, false, mask));
      assertArrayEquals(new boolean[] {PIN, PIN, true, true}, mask);
      assertEquals(2, m.getFragmentAtoms(1, false, new boolean[3]));
    }
    var m = ligand(false, cHelperCIP);
    boolean[] mask = new boolean[2];
    assertEquals(2, m.getFragmentAtoms(0, true, mask));
    assertEquals(1, m.getFragmentAtoms(0, false, mask));
    assertArrayEquals(new boolean[] {true, PIN}, mask);
  }

  @Test void membershipControl() {
    for (int code = 0; code < 64; code++) {
      Graph g = new Graph(4, code);
      int[][] d = g.distances(0, 0);
      for (int root = 0; root < 4; root++) {
        boolean[] expected = new boolean[4];
        int count = 0;
        for (int i = 0; i < 4; i++)
          if (d[root][i] < INF) {
            expected[i] = true;
            count++;
          }
        boolean[] mask = new boolean[4];
        assertEquals(count, g.mol.getFragmentAtoms(root, false, mask));
        assertArrayEquals(expected, mask);
        assertEquals(count, g.mol.getFragmentAtoms(root, false, null));
        int[] atoms = g.mol.getFragmentAtoms(root);
        assertArrayEquals(atoms, g.mol.getFragmentAtoms(root, false));
        assertEquals(count, atoms.length);
        for (int i : atoms) {
          assertTrue(expected[i]);
          expected[i] = false;
        }
      }
    }
    var m = ligand(true, cHelperNeighbours);
    assertArrayEquals(new int[] {0}, m.getFragmentAtoms(0));
    assertArrayEquals(new int[] {0, 1}, m.getFragmentAtoms(0, true));
    assertEquals(-1, m.getPathLength(0, 1));
    m.addAtom(1);
    m.addBond(0, 2);
    m.ensureHelperArrays(cHelperNeighbours);
    assertEquals(1, m.getPathLength(0, 2));
    assertEquals(1, m.getFragmentAtoms(0, false, new boolean[m.getAtoms()]));
    assertEquals(2, m.getFragmentAtoms(0, false, new boolean[m.getAllAtoms()]));
    assertEquals(3, m.getFragmentAtoms(2, true, null));
  }
}
