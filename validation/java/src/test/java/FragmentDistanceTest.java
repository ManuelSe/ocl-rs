import static com.actelion.research.chem.descriptor.flexophore.calculator.StructureCalculator.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule3D;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;

class FragmentDistanceTest {
  @Test
  void componentsAndSeeds() {
    var m = new Molecule3D();
    for (int z : new int[] {6, 7, 6, 8, 1}) m.addAtom(z);
    m.addBond(1, 3, 1);
    m.addBond(0, 2, 1);
    m.addBond(2, 4, 1);
    m.ensureHelperArrays(Molecule3D.cHelperNeighbours);
    var seeds = new ArrayList<Integer>();
    assertArrayEquals(new int[] {1, 2, 1, 2}, getAtomToGroups(m, seeds));
    assertEquals(List.of(0, 1), seeds);
    assertArrayEquals(new int[] {1, 2, 1, 2}, getAtomToGroups(m));
    assertEquals(List.of(List.of(0, 2), List.of(1, 3)), getConnexComponents(m));
    int[][] dist = getNumberOfBondsBetweenAtoms(m, 3, null);
    assertEquals(2, dist[0][4]);
    assertEquals(-1, dist[1][4]);
  }

  @Test
  void pathAndCycle() {
    for (int size = 3; size <= 12; size++) {
      for (boolean cycle : new boolean[] {false, true}) {
        var m = new Molecule3D();
        for (int i = 0; i < size; i++) m.addAtom(6);
        for (int i = size - 1; i > 0; i--) m.addBond(i, i - 1, 1);
        if (cycle) m.addBond(0, size - 1, 1);
        int[][] work = new int[size][size];
        for (int limit = size; limit >= 0; limit--) {
          assertSame(work, getNumberOfBondsBetweenAtoms(m, limit, work));
          for (int i = 0; i < size; i++)
            for (int j = 0; j < size; j++) {
              int d = Math.abs(i - j);
              if (cycle) d = Math.min(d, size - d);
              assertEquals(d <= limit ? d : -1, work[i][j]);
            }
        }
      }
    }
  }
}
