import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class RingWalkCostTest {
  private static final boolean PIN = true;

  private static class Prism extends StereoMolecule {
    long reads;

    @Override
    public int getConnAtom(int atom, int i) {
      reads++;
      return super.getConnAtom(atom, i);
    }

    Prism(int n) {
      for (int i = 0; i < 2 * n; i++) addAtom(6);
      for (int i = 0; i < n; i++) {
        addBond(i, (i + 1) % n, 1);
        addBond(i + n, (i + 1) % n + n, 1);
        addBond(i, i + n, 1);
      }
      ensureHelperArrays(Molecule.cHelperNeighbours);
      reads = 0;
    }
  }

  @Test
  void backtrack() {
    var m = new Prism(16);
    var rings = new RingCollection(m, RingCollection.MODE_SMALL_RINGS_ONLY, 100);
    // The threshold for early exit is not a hard upper bound.
    assertTrue(rings.getSize() >= 1024);
    assertEquals(PIN, m.reads > 1_000_000, "neighbour reads " + m.reads);
  }

  @Test
  void cube() {
    for (int limit = 4; limit <= 8; limit++) {
      var rings = new RingCollection(new Prism(4), RingCollection.MODE_SMALL_RINGS_ONLY, limit);
      int[] counts = new int[9];
      for (int i = 0; i < rings.getSize(); i++) counts[rings.getRingSize(i)]++;
      assertArrayEquals(
          new int[] {0, 0, 0, 0, 6, 0, limit >= 6 ? 16 : 0, 0, limit >= 8 ? 6 : 0}, counts);
    }
  }
}
