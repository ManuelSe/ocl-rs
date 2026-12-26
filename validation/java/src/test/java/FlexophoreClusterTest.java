import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.descriptor.flexophore.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class FlexophoreClusterTest {
  private static final boolean PIN = true;

  private static byte[] bin(int index) {
    byte[] histogram = new byte[80];
    histogram[index] = 100;
    return histogram;
  }

  private static Set<Integer> groups(DistHist h, int threshold) {
    Set<Integer> result = new HashSet<>();
    for (ClusterNode c : h.getClusterCenter(threshold)) {
      int members = 1 << c.getIndexCenter();
      for (int neighbour : c.getClusterMember()) {
        assertEquals(0, members & (1 << neighbour));
        members |= 1 << neighbour;
      }
      assertTrue(result.add(members));
    }
    return result;
  }

  @Test void lastCluster() {
    for (int middle = 0; middle < 3; middle++) {
      DistHist h = new DistHist(3);
      Set<Integer> expected = new HashSet<>();
      for (int i = 0; i < 3; i++) {
        h.setDistHist(i, (i+1)%3, bin((i+2)%3 == middle ? 8 : 4));
        if (!PIN || i != 2) expected.add(i == middle ? 7 : (1 << middle) | (1 << i));
      }
      assertEquals(expected, groups(h, 4));
      assertEquals(expected, groups(h, 7));
      assertTrue(groups(h, 3).isEmpty());
      assertEquals(Set.of(7), groups(h, 8));
    }
  }

  @Test void equivalentCentres() {
    assertTrue(groups(new DistHist(), 0).isEmpty());
    assertTrue(groups(new DistHist(1), 0).isEmpty());
    for (int centre = 0; centre < 3; centre++) {
      DistHist h = new DistHist(3);
      for (int i = 0; i < 3; i++)
        h.setDistHist(i, (i+1)%3, bin((i+2)%3 == centre ? 8 : 4));
      List<ClusterNode> result = h.getClusterCenter(8);
      assertEquals(1, result.size());
      assertEquals(centre, result.get(0).getIndexCenter());
      assertEquals(32, result.get(0).getRMSD());
    }
    DistHist pairs = new DistHist(4);
    for (int i = 0; i < 4; i++)
      for (int j = i+1; j < 4; j++)
        pairs.setDistHist(i, j, bin(i/2 == j/2 ? 1 : 10));
    assertEquals(Set.of(3, 12), groups(pairs, 1));
  }

  @Test void lowerEdges() {
    DistHist h = new DistHist(3);
    h.setDistHist(0, 2, bin(0));
    h.setDistHist(1, 2, bin(0));
    for (int hi = 0; hi < 80; hi++) {
      for (int lo = 0; lo <= hi; lo++) {
        byte[] bins = new byte[80];
        bins[lo] = bins[hi] = 50;
        if (lo == hi) bins[hi] = 100;
        h.setDistHist(1, 0, bins);
        assertEquals(lo, h.getMinDist(0, 1));
        assertEquals(hi, h.getMaxDistInHist(1, 0));
        double fraction = (0.5 * hi) / 40;
        assertEquals(fraction, h.getRelMaxDistInHist(0, 1));
        assertEquals(fraction, h.getRelMaxDistInHist());
      }
    }
  }

  @Test void flatStorage() {
    assertSame(MDHIndexTables.getInstance(), MDHIndexTables.getInstance());
    DistHist h = new DistHist();
    byte[] storage = new byte[240];
    h.setDistHists(storage, 3, 42);
    assertSame(storage, h.getDistHists());
    assertEquals(248, h.getSizeBytes());
    assertEquals(42, h.getIdentifier());
    storage[239] = 100;
    assertEquals(100, h.getValueAtAbsolutePosition(239));
    assertEquals(100, h.getDistHist(1, 2)[79]);
    assertEquals(8, new DistHist(1).getSizeBytes());
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> h.setDistHist(3, 0, bin(0)));
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> h.setDistHist(0, 3, bin(0)));
    assertArrayEquals(bin(79), h.getDistHist(2, 1));
  }
}
