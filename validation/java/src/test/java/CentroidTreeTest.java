import static org.junit.jupiter.api.Assertions.*;

import java.util.*;
import org.junit.jupiter.api.Test;
import smile.clustering.BBDTree;

class CentroidTreeTest {
  private static final boolean PIN = true;

  @Test
  void assignment() {
    double[][] x = {{-2, 1}, {2, 1}, {0, 2}, {-2, 1}, {4, -1}};
    var tree = new BBDTree(x);
    double[][] centers = {{-2, 1}, {3, 0}};
    double[][] sums = {{7, 7}, {7, 7}};
    int[] count = {10, 20};
    int[] tags = new int[5];
    for (int rep = 0; rep < 2; rep++) {
      assertEquals(9, tree.clustering(centers, sums, count, rep == 0 ? tags : null), 1e-13);
      assertArrayEquals(new double[] {-4, 4}, sums[0]);
      assertArrayEquals(new double[] {6, 0}, sums[1]);
      assertArrayEquals(new int[] {3, 2}, count);
      assertArrayEquals(new int[] {0, 1, 0, 0, 1}, tags);
    }
  }

  @Test
  void adjacent() {
    for (double low : new double[] {0x1p22, 0x1p26}) {
      double high = Math.nextUp(low);
      assertEquals(low, (low + high) / 2);
      double upper = Math.nextUp(high);
      assertEquals(upper, (high + upper) / 2);
      double[][] pair = {{high}, {upper}};
      int[] labels = new int[2];
      double gap = upper - high;
      assertEquals(
          PIN ? gap * gap : 0,
          new BBDTree(pair).clustering(pair, new double[2][1], new int[2], labels));
      assertArrayEquals(new int[] {PIN ? 1 : 0, 1}, labels);
      for (double[][] x : List.of(new double[][] {{low}, {high}}, new double[][] {{high}, {low}})) {
        if (PIN) assertThrows(StackOverflowError.class, () -> new BBDTree(x));
        else {
          var tree = new BBDTree(x);
          double[][] sums = new double[2][1];
          int[] counts = new int[2], tags = new int[2];
          assertEquals(0, tree.clustering(x, sums, counts, tags));
          assertArrayEquals(new int[] {1, 1}, counts);
          assertArrayEquals(new int[] {0, 1}, tags);
          assertArrayEquals(x, sums);
        }
      }
    }
  }
}
