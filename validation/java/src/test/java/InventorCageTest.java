import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.coords.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class InventorCageTest {
  // Strip the optional single pendant carbon. Inspect edges directly, without ring helpers.
  static boolean[][] cage(StereoMolecule m) {
    int[] degree = new int[m.getAllAtoms()];
    for (int b = 0; b < m.getAllBonds(); b++)
      for (int side = 0; side < 2; side++) degree[m.getBondAtom(side, b)]++;
    int[] index = new int[degree.length];
    int size = 0;
    for (int i = 0; i < degree.length; i++) {
      assertEquals(6, m.getAtomicNo(i));
      index[i] = degree[i] == 1 ? -1 : size++;
    }
    assertTrue(degree.length - size <= 1);
    boolean[][] graph = new boolean[size][size];
    for (int b = 0; b < m.getAllBonds(); b++) {
      int i = index[m.getBondAtom(0, b)], j = index[m.getBondAtom(1, b)];
      if (i < 0 || j < 0) continue;
      assertNotEquals(i, j);
      assertFalse(graph[i][j]);
      graph[i][j] = graph[j][i] = true;
    }
    return graph;
  }

  // A cycle is rooted at its least vertex. Each orientation is counted once.
  static void walk(boolean[][] graph, int root, int node, long visited, int depth, int[] cycles) {
    if (depth >= 3 && graph[node][root]) cycles[depth]++;
    if (depth == 6) return;
    for (int j = root + 1; j < graph.length; j++)
      if (graph[node][j] && (visited & (1L << j)) == 0)
        walk(graph, root, j, visited | (1L << j), depth + 1, cycles);
  }

  static int[] cycles(boolean[][] graph) {
    int[] count = new int[7];
    for (int i = 0; i < graph.length; i++) walk(graph, i, i, 1L << i, 1, count);
    for (int i = 0; i < count.length; i++) {
      assertEquals(0, count[i] % 2);
      count[i] /= 2;
    }
    return count;
  }

  @Test
  void faces() {
    var counts = new TreeMap<Integer, Integer>();
    for (var t : new InventorDefaultTemplateList()) {
      var m = t.getFragment();
      assertTrue(m.isFragment());
      assertFalse(t.keepAbsoluteOrientation());
      var graph = cage(m);
      counts.merge(m.getAllAtoms(), 1, Integer::sum);
      int[] c = cycles(graph);
      assertEquals(0, c[3]);
      int twos = 0;
      for (boolean[] row : graph) {
        int degree = 0;
        for (boolean edge : row) if (edge) degree++;
        if (degree == 2) twos++;
        else assertEquals(3, degree);
      }
      assertEquals(graph.length == 10 ? 6 : 0, twos);
      switch (graph.length) {
        case 60 -> {
          assertEquals(0, c[4]);
          assertEquals(12, c[5]);
          assertEquals(20, c[6]);
        }
        case 10 -> {
          assertEquals(0, c[4] + c[5]);
          assertEquals(4, c[6]);
        }
        case 8 -> assertEquals(6, c[4]);
        default -> fail("Unexpected cage");
      }
      for (int j = 1; j < graph.length; j++)
        if (graph[0][j]) {
          graph[0][j] = graph[j][0] = false;
          assertFalse(Arrays.equals(c, cycles(graph)));
          break;
        }
    }
    assertEquals(Map.of(60, 1, 61, 1, 10, 1, 11, 3, 8, 1, 9, 1), counts);
  }

  @Test
  void unitScaleAndIsolation() {
    var a = new InventorDefaultTemplateList();
    var b = new InventorDefaultTemplateList();
    for (int k = 0; k < a.size(); k++) {
      var t = a.get(k);
      var m = t.getFragment();
      assertNotSame(m, b.get(k).getFragment());
      assertNotSame(t.getFFP(), b.get(k).getFFP());
      assertArrayEquals(new SSSearcherWithIndex().createLongIndex(m), t.getFFP());
      double sum = 0;
      for (int j = 0; j < m.getAllBonds(); j++) {
        int left = m.getBondAtom(0, j), right = m.getBondAtom(1, j);
        sum +=
            Math.hypot(m.getAtomX(left) - m.getAtomX(right), m.getAtomY(left) - m.getAtomY(right));
      }
      double scale = sum / m.getAllBonds();
      assertTrue(scale > 0);
      for (int i = 0; i < m.getAllAtoms(); i++) {
        assertEquals(m.getAtomX(i) / scale, t.getNormalizedAtomX(i), 1e-12);
        assertEquals(m.getAtomY(i) / scale, t.getNormalizedAtomY(i), 1e-12);
        m.setAtomX(i, -3 * m.getAtomX(i));
        m.setAtomY(i, 3 * m.getAtomY(i));
      }
      t.normalizeCoordinates();
      for (int i = 0; i < m.getAllAtoms(); i++) {
        assertEquals(-b.get(k).getNormalizedAtomX(i), t.getNormalizedAtomX(i), 1e-12);
        assertEquals(b.get(k).getNormalizedAtomY(i), t.getNormalizedAtomY(i), 1e-12);
      }
    }
    a.clear();
    assertEquals(8, b.size());
  }

  static final class Path extends InventorChain {
    Path(int length) {
      super(length);
    }

    void test(int n) {
      assertEquals(n, getChainLength());
      assertEquals(n, getRingBonds().length);
      assertEquals(n, getRingAtoms().length);
      for (int i = 0; i < n; i++) {
        mAtom[i] = n - 1 - i;
        mBond[i] = i + 17;
      }
      for (int i = 0; i < n; i++) {
        assertEquals(n - i - 1, getRingAtoms()[i]);
        assertEquals(i + 17, getRingBonds()[i]);
      }
    }
  }

  static final class Part extends InventorFragment {
    Part(StereoMolecule m) {
      super(m, 2, false);
      mGlobalAtom[0] = 2;
      mGlobalAtom[1] = 1;
    }

    int atom(int i) {
      return getGlobalAtom(i);
    }
  }

  @Test
  void localIndices() {
    for (int n : new int[] {0, 1, 3, 7, 60}) new Path(n).test(n);
    assertThrows(NegativeArraySizeException.class, () -> new InventorChain(-1));
    var m = new StereoMolecule();
    m.addAtom(6);
    m.addAtom(8);
    m.addAtom(12);
    m.setAtomCharge(1, -1);
    m.setAtomCharge(2, 2);
    Part fragment = new Part(m);
    var pos = new InventorCharge(fragment, 0, 2);
    var neg = new InventorCharge(fragment, 1, -1);
    assertEquals(2, fragment.atom(pos.atom));
    assertEquals(m.getAtomCharge(fragment.atom(pos.atom)), pos.charge);
    assertEquals(m.getAtomCharge(fragment.atom(neg.atom)), neg.charge);
    pos.charge--;
    assertEquals(2, m.getAtomCharge(2));
    assertEquals(-1, neg.charge);
  }
}
