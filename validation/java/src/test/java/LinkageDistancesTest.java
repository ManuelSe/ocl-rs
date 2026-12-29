import static org.junit.jupiter.api.Assertions.*;

import java.util.*;
import org.junit.jupiter.api.Test;
import smile.clustering.HierarchicalClustering;
import smile.clustering.linkage.*;

class LinkageDistancesTest {
  private static final boolean PIN = true;
  private static final double EPS = 2e-6;

  private static double[][] data() {
    // Coordinates 0, 6, 2, 14. Input in lower triangular storage.
    return new double[][] {{0}, {6, 0}, {2, 4, 0}, {14, 8, 12, 0}};
  }

  private static List<Linkage> links(double[][] d) {
    return List.of(
        new SingleLinkage(d),
        new CompleteLinkage(d),
        new UPGMALinkage(d),
        new WPGMALinkage(d),
        new UPGMCLinkage(d),
        new WPGMCLinkage(d),
        new WardLinkage(d));
  }

  @Test
  void hierarchy() {
    // Ward heights are sqrt(2 * increase in the within-cluster squared error).
    double[] second = {4, 6, 5, 5, 5, 5, 5 * Math.sqrt(4. / 3)};
    double[] last = {8, 14, 34. / 3, 10.5, 34. / 3, 10.5, 34. / 3 * Math.sqrt(1.5)};
    var input = data();
    int i = 0;
    for (var link : links(input)) {
      assertEquals(4, link.size());
      var fit = new HierarchicalClustering(link);
      assertArrayEquals(new double[] {2, second[i], last[i]}, fit.getHeight(), EPS);
      assertArrayEquals(new int[][] {{0, 2}, {1, 4}, {3, 5}}, fit.getTree());
      var labels = fit.partition(2);
      assertEquals(labels[0], labels[1]);
      assertEquals(labels[1], labels[2]);
      assertNotEquals(labels[0], labels[3]);
      assertArrayEquals(data(), input);
      i++;
    }
  }

  private static void distances(Linkage link, double near, double far) {
    assertEquals(near, link.d(0, 1), 2e-5);
    assertEquals(near, link.d(1, 0), 2e-5);
    assertEquals(far, link.d(0, 3), 2e-5);
    assertEquals(far, link.d(3, 0), 2e-5);
  }

  @Test
  void ascending() {
    var single = new SingleLinkage(data());
    assertEquals("single linkage", single.toString());
    single.merge(0, 2);
    distances(single, 4, 12);
    var complete = new CompleteLinkage(data());
    assertEquals("complete linkage", complete.toString());
    complete.merge(0, 2);
    distances(complete, 6, 14);
    var upgma = new UPGMALinkage(data());
    assertEquals("UPGMA linkage", upgma.toString());
    upgma.merge(0, 2);
    distances(upgma, 5, 13);
    var wpgma = new WPGMALinkage(data());
    assertEquals("WPGMA linkage", wpgma.toString());
    wpgma.merge(0, 2);
    distances(wpgma, 5, 13);
    var upgmc = new UPGMCLinkage(data());
    assertEquals("UPGMC linkage", upgmc.toString());
    upgmc.merge(0, 2);
    distances(upgmc, 25, 169);
    var wpgmc = new WPGMCLinkage(data());
    assertEquals("WPGMC linkage", wpgmc.toString());
    wpgmc.merge(0, 2);
    distances(wpgmc, 25, 169);
    var ward = new WardLinkage(data());
    assertEquals("Ward's linkage", ward.toString());
    ward.merge(0, 2);
    distances(ward, 100. / 3, 676. / 3);
  }

  @Test
  void reversed() {
    var ordered = links(data());
    var reversed = links(data());
    for (int i = 0; i < 7; i++) {
      var ref = ordered.get(i);
      var test = reversed.get(i);
      ref.merge(0, 2);
      test.merge(2, 0);
      if (PIN && i >= 4) {
        assertEquals(i == 6 ? 46.370373 : 30.625, test.d(2, 1), 2e-5);
        assertEquals(i == 6 ? 226.22223 : 169.75, test.d(2, 3), 2e-5);
        assertEquals(i == 6 ? 4. / 9 : .25, test.d(2, 2), 2e-6);
      } else {
        assertEquals(ref.d(0, 1), test.d(2, 1));
        assertEquals(ref.d(0, 3), test.d(2, 3));
        assertEquals(0, test.d(2, 2));
        ref.merge(0, 1);
        test.merge(2, 1);
        assertEquals(ref.d(0, 3), test.d(2, 3));
      }
    }
  }
}
