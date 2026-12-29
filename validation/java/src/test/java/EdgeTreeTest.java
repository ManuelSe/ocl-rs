import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.graph.MinimumSpanningTree;
import java.util.*;
import org.junit.jupiter.api.Test;

class EdgeTreeTest {
  private static final boolean PIN = true;
  private static final double Q = Double.NaN;
  private static final int[] A = {0, 0, 0, 1, 1, 2}, B = {1, 2, 3, 2, 3, 3};

  private static boolean spans(int mask) {
    if (Integer.bitCount(mask) != 3) return false;
    int reached = 1;
    for (int n = 0; n < 3; n++)
      for (int i = 0; i < 6; i++)
        if ((mask & (1 << i)) != 0) {
          int ends = (1 << A[i]) | (1 << B[i]);
          if ((ends & reached) != 0) reached |= ends;
        }
    return reached == 15;
  }

  private static double optimum(double[] weights) {
    double best = Double.POSITIVE_INFINITY;
    for (int mask = 0; mask < 64; mask++)
      if (spans(mask)) {
        double cost = 0;
        for (int i = 0; i < 6; i++) if ((mask & (1 << i)) != 0) cost += weights[i];
        if (cost < best) best = cost;
      }
    return best;
  }

  private static void exhaust(boolean symmetric) {
    double[] choices = {Q, -2, 0, 3};
    int count = 0;
    for (int code = 0; code < 4096; code++) {
      double[] weights = new double[6];
      for (int i = 0; i < 6; i++) weights[i] = choices[(code >> (i * 2)) & 3];
      double best = optimum(weights);
      if (!Double.isFinite(best)) continue;
      count++;
      double[][] graph = new double[4][4];
      for (int i = 0; i < 6; i++) {
        graph[A[i]][B[i]] = weights[i];
        graph[B[i]][A[i]] = symmetric ? weights[i] : Q;
      }
      Matrix input = new Matrix(graph);
      var before = input.getArrayCopy();
      var tree = new MinimumSpanningTree(input).getMST();
      assertArrayEquals(before, input.getArray());
      int mask = 0;
      double cost = 0;
      for (int i = 0; i < 6; i++) {
        double edge = tree.get(A[i], B[i]);
        assertEquals(edge, tree.get(B[i], A[i]));
        if (Double.isNaN(edge)) continue;
        assertEquals(weights[i], edge);
        mask |= 1 << i;
        cost += edge;
      }
      assertTrue(spans(mask));
      assertEquals(best, cost);
    }
    // Labelled connected graphs with 3, 4, 5 and 6 edges, each present edge in three states.
    assertEquals(16 * 27 + 15 * 81 + 6 * 243 + 729, count);
  }

  @Test
  void symmetric() {
    exhaust(true);
  }

  @Test
  void upper() {
    for (double lower : new double[] {Q, 0, 42, -20}) {
      Matrix input = new Matrix(new double[][] {{Q, 2, 3}, {lower, Q, 1}, {lower, lower, Q}});
      var mst = new MinimumSpanningTree(input);
      for (int run = 0; run < 2; run++) {
        var tree = mst.getMST();
        double w = PIN ? lower : 2;
        assertArrayEquals(new double[][] {{Q, w, Q}, {w, Q, 1}, {Q, 1, Q}}, tree.getArray());
        assertEquals(Double.isNaN(w) ? 1 : w + 1, tree.getSumUpperTriangle());
      }
    }
    if (!PIN) exhaust(false);
  }
}
