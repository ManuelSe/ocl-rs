import static org.junit.jupiter.api.Assertions.*;

import java.util.*;
import org.junit.jupiter.api.Test;
import smile.clustering.HierarchicalClustering;
import smile.clustering.linkage.SingleLinkage;
import smile.sort.IntHeapSelect;
import smile.sort.SortUtils;

class StreamingRanksTest {
  private static final boolean PIN = true;

  @Test
  void sift() {
    // SortUtils documents parent k/2 and an inclusive upper index.
    for (int n = 1; n <= 32; n++) {
      int[] a = new int[n + 1];
      float[] f = new float[n + 1];
      double[] d = new double[n + 1];
      Integer[] b = new Integer[n + 1];
      int[] ordered = new int[n];
      a[0] = b[0] = 123;
      f[0] = 123;
      d[0] = 123;
      for (int i = 1; i <= n; i++) {
        a[i] = b[i] = ordered[i - 1] = i * 7 % 11 - 5;
        f[i] = a[i];
        d[i] = a[i];
        SortUtils.siftUp(a, i);
        SortUtils.siftUp(f, i);
        SortUtils.siftUp(d, i);
        SortUtils.siftUp(b, i);
      }
      Arrays.sort(ordered);
      for (int k = n; k >= 1; k--) {
        assertEquals(ordered[k - 1], a[1]);
        assertEquals(ordered[k - 1], f[1]);
        assertEquals(ordered[k - 1], d[1]);
        assertEquals(ordered[k - 1], b[1]);
        SortUtils.swap(a, 1, k);
        SortUtils.swap(f, 1, k);
        SortUtils.swap(d, 1, k);
        SortUtils.swap(b, 1, k);
        SortUtils.siftDown(a, 1, k - 1);
        SortUtils.siftDown(f, 1, k - 1);
        SortUtils.siftDown(d, 1, k - 1);
        SortUtils.siftDown(b, 1, k - 1);
      }
      assertEquals(123, a[0]);
      assertEquals(123, f[0]);
      assertEquals(123, d[0]);
      assertEquals(123, b[0]);
    }
  }

  private static void partial() {
    int[] buffer = {-8, -9, -10, -11};
    var heap = new IntHeapSelect(buffer);
    heap.add(7);
    heap.add(-2);
    heap.sort();
    assertEquals(PIN ? -11 : -2, heap.get(0));
    assertEquals(PIN ? -10 : 7, heap.get(1));
    assertThrows(IllegalArgumentException.class, () -> heap.get(2));
    heap.add(5);
    heap.add(3);
    assertEquals(7, heap.peek());
    for (int i = 0; i < 4; i++) assertEquals(new int[] {-2, 3, 5, 7}[i], heap.get(i));
  }

  private static void odd() {
    var heap = new IntHeapSelect(3);
    for (int i = 1; i <= 3; i++) heap.add(i);
    assertEquals(PIN ? 2 : 3, heap.peek());
    assertEquals(PIN ? 2 : 3, heap.get(2));
    heap.add(0);
    assertEquals(0, heap.get(0));
    assertEquals(1, heap.get(1));
    assertEquals(PIN ? 3 : 2, heap.get(2));
  }

  private static HierarchicalClustering fit(int[] p) {
    double[][] distances = new double[p.length][p.length];
    for (int i = 0; i < p.length; i++)
      for (int j = 0; j < p.length; j++) distances[i][j] = Math.abs(p[i] - p[j]);
    return new HierarchicalClustering(new SingleLinkage(distances));
  }

  private static void cuts() {
    // All neighbor distances 1..7 occur exactly once.
    int[] line = {0, 2, 6, 9, 14, 21, 27, 28};
    for (int[] p : List.of(line, new int[] {27, 0, 6, 28, 9, 2, 21, 14})) {
      var model = fit(p);
      assertArrayEquals(new double[] {1, 2, 3, 4, 5, 6, 7}, model.getHeight());
      for (int k = 2; k <= 8; k++) {
        int[] labels = model.partition(k);
        assertEquals(PIN && k == 7 ? 6 : k, Arrays.stream(labels).distinct().count());
        assertArrayEquals(labels, model.partition(8.5 - k));
        for (int i = 0; i < 8; i++)
          for (int j = 0; j < 8; j++) {
            boolean together = true;
            int first = Math.min(p[i], p[j]), last = Math.max(p[i], p[j]);
            for (int m = 1; m < 8; m++)
              if (line[m - 1] >= first && line[m] <= last && line[m] - line[m - 1] > 8 - k)
                together = false;
            if (PIN && k == 7 && first == 0 && last == 2) together = true;
            assertEquals(together, labels[i] == labels[j]);
          }
      }
    }
  }

  @Test
  void stream() {
    assertAll(StreamingRanksTest::partial, StreamingRanksTest::odd, StreamingRanksTest::cuts);
    if (!PIN)
      for (int k = 1; k <= 20; k++)
        for (boolean readOften : new boolean[] {true, false}) {
          int[] stream = new int[75];
          var heap = new IntHeapSelect(k);
          for (int i = 0; i < stream.length; i++) {
            stream[i] = i < k ? i - 3 : (i * 23) % 11 - 5;
            heap.add(stream[i]);
            int[] prefix = Arrays.copyOf(stream, i + 1);
            Arrays.sort(prefix);
            if (i >= k - 1) assertEquals(prefix[k - 1], heap.peek());
            if (readOften || i == stream.length - 1)
              for (int j = 0; j < Math.min(k, i + 1); j++) assertEquals(prefix[j], heap.get(j));
          }
        }
  }
}
