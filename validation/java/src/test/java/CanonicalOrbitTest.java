import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class CanonicalOrbitTest {
  // Each edge joins vertex i+1 to its parent. Graphs with maximum degree four.
  private static final int[][] PARENTS = {
    {0, 1, 2, 3, 4}, // straight chain
    {0, 1, 2, 3, 1}, // 2-methylpentane
    {0, 1, 2, 3, 2}, // 3-methylpentane
    {0, 1, 2, 1, 1}, // 2,2-dimethylbutane
    {0, 1, 2, 1, 2} // 2,3-dimethylbutane
  };
  private static final int[] AUTOMORPHISMS = {2, 2, 2, 6, 8};

  @Test
  void allHexaneLabellings() {
    Set<String> isomers = new HashSet<>();
    Set<Long> labelled = new HashSet<>();
    for (int i = 0; i < PARENTS.length; i++) {
      var identities = new HashSet<String>();
      int n = labelled.size();
      assertEquals(720, enumerate(PARENTS[i], new int[6], 0, 0, identities, labelled));
      assertEquals(720 / AUTOMORPHISMS[i], labelled.size() - n);
      assertEquals(1, identities.size());
      assertTrue(isomers.add(identities.iterator().next()));
    }
    // Six labelled stars are forbidden by valence. All other labelled trees appear.
    assertEquals(6 * 6 * 6 * 6 - 6, labelled.size());
    assertEquals(5, isomers.size());
  }

  private static int enumerate(
      int[] parent, int[] p, int depth, int used, Set<String> ids, Set<Long> graphs) {
    if (depth < 6) {
      int n = 0;
      for (int i = 0; i < 6; i++)
        if ((used & (1 << i)) == 0) {
          p[depth] = i;
          n += enumerate(parent, p, depth + 1, used | (1 << i), ids, graphs);
        }
      return n;
    }
    var m = new StereoMolecule();
    for (int i = 0; i < 6; i++) m.addAtom(6);
    long mask = 0;
    int[] degree = new int[6];
    for (int j = 0; j < 5; j++) {
      int i = p[0] % 2 == 0 ? j : 4 - j;
      int a = p[i + 1], b = p[parent[i]];
      if ((p[1] + j) % 2 == 0) m.addBond(a, b, cBondTypeSingle);
      else m.addBond(b, a, cBondTypeSingle);
      degree[a]++;
      degree[b]++;
      mask |= 1L << (Math.min(a, b) * 6 + Math.max(a, b));
    }
    graphs.add(mask);
    m.ensureHelperArrays(cHelperRings);
    assertEquals(14, m.getImplicitHydrogens());
    String id = m.getIDCode();
    assertNotNull(id);
    ids.add(id);
    int[] map = m.getCanonizer().getGraphIndexes();
    var decoded = new IDCodeParser(false).getCompactMolecule(id);
    decoded.ensureHelperArrays(cHelperNeighbours);
    assertEquals(6, decoded.getAtoms());
    assertEquals(5, decoded.getBonds());
    assertEquals(6, Arrays.stream(map).distinct().count());
    for (int a = 0; a < 6; a++) {
      assertEquals(6, decoded.getAtomicNo(map[a]));
      assertEquals(4 - degree[a], decoded.getImplicitHydrogens(map[a]));
      for (int b = a + 1; b < 6; b++) {
        int edge = decoded.getBond(map[a], map[b]);
        assertEquals((mask & (1L << (a * 6 + b))) != 0, edge >= 0);
        if (edge >= 0) assertEquals(1, decoded.getBondOrder(edge));
      }
    }
    return 1;
  }
}
