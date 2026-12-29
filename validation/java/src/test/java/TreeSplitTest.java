import static org.junit.jupiter.api.Assertions.*;

import java.io.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import smile.data.*;
import smile.regression.*;

class TreeSplitTest {
  private static final boolean PIN = true;
  private static final double[][] X = {{0}, {1}, {2}, {3}, {4}, {5}, {6}, {7}};
  private static final double[] Y = {0, 0, 4, 4, 10, 10, 11, 11};

  private static RegressionTree copy(RegressionTree tree) throws Exception {
    var buf = new ByteArrayOutputStream();
    try (var out = new ObjectOutputStream(buf)) {
      out.writeObject(tree);
    }
    try (var in = new ObjectInputStream(new ByteArrayInputStream(buf.toByteArray()))) {
      return (RegressionTree) in.readObject();
    }
  }

  @Test
  void dense() throws Exception {
    var data = new AttributeDataset("steps", X, Y);
    var attributes = data.attributes();
    for (var tree :
        List.of(
            new RegressionTree(X, Y, 2, 2),
            new RegressionTree(data, 2, 2),
            new RegressionTree(attributes, X, Y, 2, 2),
            new RegressionTree.Trainer(2).setNodeSize(2).train(X, Y),
            new RegressionTree.Trainer(attributes, 4).setMaxNodes(2).setNodeSize(2).train(X, Y))) {
      assertNotNull(tree.getRoot());
      assertEquals(2, tree.maxDepth());
      assertTrue(tree.dot().contains("0 -> 1"));
      Regression<double[]> model = copy(tree);
      assertArrayEquals(
          new double[] {2, 2, 10.5, 10.5},
          model.predict(new double[][] {{-100}, {3.5}, {Math.nextUp(3.5)}, {100}}));
      assertEquals(tree.dot(), ((RegressionTree) model).dot());
    }
    // The default minimum leaf size is five.
    for (var tree :
        List.of(
            new RegressionTree(X, Y, 2),
            new RegressionTree(data, 2),
            new RegressionTree(attributes, X, Y, 2))) {
      assertEquals(1, tree.maxDepth());
      assertEquals(6.25, tree.predict(new double[] {1}));
    }
  }

  @Test
  void masks() {
    var data = new AttributeDataset("steps", X, Y);
    int[][] order = {{0, 1, 2, 3, 4, 5, 6, 7}};
    int[] used = {1, 1, 0, 0, 0, 0, 1, 1};
    var leaves = new ArrayList<int[]>();
    RegressionTree.NodeOutput output =
        mask -> {
          leaves.add(mask.clone());
          return mask[0] == 1 ? -7 : 13;
        };
    var custom = new RegressionTree(data, 2, 2, 1, order, used.clone(), output);
    assertEquals(2, leaves.size());
    assertArrayEquals(new int[] {1, 1, 0, 0, 0, 0, 0, 0}, leaves.get(0));
    assertArrayEquals(new int[] {0, 0, 0, 0, 0, 0, 1, 1}, leaves.get(1));
    assertEquals(-7, custom.predict(X[1]));
    assertEquals(13, custom.predict(X[7]));
    var forbidden = new RegressionTree(data, 2, 2, 1, order, used.clone(), null, new double[] {-1});
    assertEquals(1, forbidden.maxDepth());
    assertEquals(5.5, forbidden.predict(X[0]));
    var allowed =
        new RegressionTree(
            data.attributes(), X, Y, 2, 2, 1, null, used.clone(), null, new double[] {1});
    assertEquals(0, allowed.predict(X[0]));
    assertEquals(11, allowed.predict(X[7]));
  }

  private static double sse(double[] y, int from, int to) {
    double mean = 0, sum = 0;
    for (int i = from; i < to; i++) mean += y[i];
    mean /= to - from;
    for (int i = from; i < to; i++) sum += (y[i] - mean) * (y[i] - mean);
    return sum;
  }

  private static void priority() {
    for (int offset : new int[] {0, -12, 32}) {
      double[] y = Arrays.stream(Y).map(a -> a + offset).toArray();
      int best = -1;
      double loss = Double.POSITIVE_INFINITY;
      for (int k = 2; k <= 6; k++) {
        double error = sse(y, 0, k) + sse(y, k, 8);
        if (error < loss) {
          best = k;
          loss = error;
        }
      }
      assertEquals(4, best);
      assertEquals(16, sse(y, 0, 4));
      assertEquals(1, sse(y, 4, 8));
      var tree = new RegressionTree(X, y, 3, 2);
      assertEquals(3, tree.maxDepth());
      boolean wrong = PIN && offset >= 0;
      double residual = 0;
      for (int i = 0; i < 8; i++) {
        double prediction = tree.predict(X[i]);
        double expected = wrong ? (i < 4 ? 2 : Y[i]) : (i < 4 ? Y[i] : 10.5);
        assertEquals(expected + offset, prediction);
        residual += Math.pow(y[i] - prediction, 2);
      }
      assertEquals(wrong ? 16 : 1, residual);
      double parent = 8 * Math.pow(6.25 + offset, 2);
      double child = 4 * Math.pow((wrong ? 10.5 : 2) + offset, 2);
      assertEquals(sse(y, 0, 8) - residual + (PIN ? parent + child : 0), tree.importance()[0]);
    }
    var nominal = new NominalAttribute("class", new String[] {"A", "B"});
    var t =
        new RegressionTree(
            new Attribute[] {nominal},
            new double[][] {{0}, {0}, {1}, {1}},
            new double[] {1, 1, 5, 5},
            2,
            2);
    assertEquals(1, t.predict(new double[] {0}));
    assertEquals(5, t.predict(new double[] {1}));
    assertEquals(PIN ? 0 : 16, t.importance()[0]);
  }

  private static void sparse() throws Exception {
    int[][] x = {{0, 2}, {2}, {3}, {4}};
    double[] y = {8, 8, -1, -1};
    var tree = new RegressionTree(5, x, y, 2, 2);
    for (var t :
        List.of(
            tree,
            copy(tree),
            new RegressionTree.Trainer(5, 2).setNodeSize(2).train(x, y),
            new RegressionTree.Trainer(2).setNodeSize(2).train(x, y))) {
      assertEquals(8, t.predict(new int[] {2}));
      assertEquals(PIN ? -1 : 8, t.predict(new int[] {0, 2}));
      assertEquals(-1, t.predict(new int[] {3}));
      assertArrayEquals(new double[] {0, 0, PIN ? 0 : 81, 0, 0}, t.importance());
      if (PIN) {
        assertThrows(ArrayIndexOutOfBoundsException.class, () -> t.predict(new int[0]));
        assertThrows(NullPointerException.class, t::dot);
      } else {
        assertEquals(-1, t.predict(new int[0]));
        assertTrue(t.dot().contains("feature 2 present"));
      }
    }
    int[][] emptyFirst = {{}, {3}, {2}, {0, 2}};
    var inferred = new RegressionTree.Trainer(2).setNodeSize(2);
    var labels = new double[] {-1, -1, 8, 8};
    if (PIN)
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> inferred.train(emptyFirst, labels));
    else {
      var trained = inferred.train(emptyFirst, labels);
      assertEquals(4, trained.importance().length);
      assertEquals(-1, trained.predict(new int[0]));
      assertEquals(8, trained.predict(new int[] {2}));
    }
    int[][] reversed = {{2}, {0, 2}, {3}, {4}};
    if (PIN)
      assertThrows(
          ArrayIndexOutOfBoundsException.class, () -> new RegressionTree(5, reversed, y, 2, 2));
    else assertEquals(8, new RegressionTree(5, reversed, y, 2, 2).predict(new int[] {2}));
    var custom =
        new RegressionTree(5, x, y, 2, 2, new int[] {1, 1, 1, 1}, mask -> mask[0] + mask[1]);
    assertEquals(PIN ? 1 : 2, custom.predict(new int[] {2}));
    assertEquals(3.5, new RegressionTree(5, x, y, 2).predict(new int[0]));
  }

  @Test
  void reductions() {
    assertAll(TreeSplitTest::priority, TreeSplitTest::sparse);
  }
}
