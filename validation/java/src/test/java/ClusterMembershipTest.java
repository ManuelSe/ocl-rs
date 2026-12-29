import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.descriptor.flexophore.*;
import com.actelion.research.chem.descriptor.flexophore.completegraphmatcher.HistogramMatchCalculator;
import java.util.*;
import org.junit.jupiter.api.Test;

class ClusterMembershipTest {
  private static final boolean PIN = true;

  static ClusterNode make(int center, int... members) {
    var c = new ClusterNode(center);
    for (int i : members) c.add(i);
    return c;
  }

  @Test
  void membershipKey() throws Exception {
    var a = make(0, 1, 2);
    var b = make(1, 2, 0);
    assertTrue(a.equals(b));
    assertTrue(b.equals(a));
    assertEquals(
        PIN ? Object.class : ClusterNode.class,
        ClusterNode.class.getMethod("hashCode").getDeclaringClass());
    if (PIN) {
      assertThrows(NullPointerException.class, () -> a.equals(null));
      assertThrows(ClassCastException.class, () -> a.equals("0,1,2"));
    } else {
      assertFalse(a.equals(null));
      assertFalse(a.equals("0,1,2"));
      var set = new HashSet<ClusterNode>();
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
          if (i != j) {
            var v = make(i, j, 3 - i - j);
            v.setRMSD(i + 3 * j);
            assertEquals(a.hashCode(), v.hashCode());
            set.add(v);
          }
      assertEquals(1, set.size());
      assertTrue(set.contains(b));
      assertFalse(set.contains(make(1, 1, 2)));
    }
  }

  @Test
  void squaredDistance() {
    var a = make(0);
    assertFalse(a.isCluster());
    a.add(1);
    a.add(2);
    assertTrue(a.isCluster());
    assertEquals(List.of(1, 2), a.getClusterMember());
    assertEquals(0, a.getIndexCenter());
    var hist = new DistHist(3);
    byte[] v = new byte[80];
    v[3] = 80;
    v[5] = 20;
    hist.setDistHist(0, 1, v);
    v[3] = 0;
    v[4] = 80;
    hist.setDistHist(0, 2, v);
    a.setRMSD(ClusterNode.getRMSD(a, hist));
    assertEquals(25, a.getRMSD());
    var b = make(2, 1, 0);
    b.setRMSD(36);
    assertEquals(a, b);
    assertTrue(a.compareTo(b) < 0);
    assertTrue(b.compareTo(a) > 0);
    assertNotEquals(a, make(1, 2));
    assertNotEquals(a, make(0, 1, 1));
  }

  @Test
  void overlapMetrics() {
    var d = new DistHist(3);
    byte[] a = new byte[80], b = new byte[80];
    a[0] = 20;
    a[1] = 80;
    b[1] = 30;
    b[2] = 20;
    b[79] = 50;
    d.setDistHist(0, 2, a);
    d.setDistHist(1, 2, b);
    assertEquals(30.0 / 170, HistogramMatchCalculator.getFractionOverlapIntegral(d, 0, 2, d, 2, 1));
    assertEquals(.5, HistogramMatchCalculator.getFractionOverlappingBins(d, 1, 2, d, 0, 2));
    assertEquals(.3, HistogramMatchCalculator.getPercentageOverlap(d, 2, 0, d, 1, 2));
    assertEquals(1, HistogramMatchCalculator.getPercentageOverlap(d, 0, 2, d, 2, 0));
  }
}
