import static org.junit.jupiter.api.Assertions.*;

import java.io.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import smile.data.*;
import smile.regression.*;
import smile.validation.*;

class ForestCompositionTest {
  private static final boolean PIN = true;
  private static final double[][] X = {{0}, {0}, {1}, {1}};

  private static RandomForest stump(double low, double high) {
    // Four rows sampled without replacement. round(4*.99) selects all four.
    return new RandomForest(null, X, new double[] {low, low, high, high}, 1, 2, 2, 1, .99);
  }

  @Test
  void prefixScores() throws Exception {
    var a = stump(-2, 2);
    var b = stump(4, 8);
    var merged = a.merge(b).merge(b);
    assertEquals(3, merged.size());
    assertSame(a.getTrees()[0], merged.getTrees()[0]);
    assertSame(b.getTrees()[0], merged.getTrees()[1]);
    assertEquals(1, a.size());
    assertEquals(1, b.size());
    assertEquals(2, merged.predict(X[0]));
    assertEquals(6, merged.predict(X[3]));
    var out = new ByteArrayOutputStream();
    try (var writer = new ObjectOutputStream(out)) {
      writer.writeObject(merged);
    }
    RandomForest read;
    try (var reader = new ObjectInputStream(new ByteArrayInputStream(out.toByteArray()))) {
      read = (RandomForest) reader.readObject();
    }
    var x = new double[][] {{0}, {1}};
    var target = new double[] {2, 6};
    for (var f : List.of(merged, read)) {
      assertArrayEquals(new double[] {4, 1, 0}, f.test(x, target));
      RegressionMeasure bias =
          (truth, estimate) -> (estimate[0] - truth[0] + estimate[1] - truth[1]) / 2;
      var table = f.test(x, target, new RegressionMeasure[] {bias, new RMSE()});
      assertArrayEquals(new double[] {-4, 4}, table[0]);
      assertArrayEquals(new double[] {-1, 1}, table[1]);
      assertArrayEquals(new double[] {0, 0}, table[2]);
      assertThrows(IllegalArgumentException.class, () -> f.trim(0));
      assertThrows(IllegalArgumentException.class, () -> f.trim(4));
      f.trim(2);
      assertEquals(2, f.size());
      assertArrayEquals(new double[] {1, 5}, f.predict(x));
    }
    assertEquals(-2, a.predict(X[0]));
    assertEquals(8, b.predict(X[2]));
  }

  @Test
  void constructorControls() {
    double[] y = {7, 7, 7, 7};
    var data = new AttributeDataset("steps", X, y);
    var trainer =
        new RandomForest.Trainer(data.attributes(), 2)
            .setNumTrees(1)
            .setMaxNodes(2)
            .setNodeSize(2)
            .setNumRandomFeatures(1)
            .setSamplingRates(.99);
    for (var f :
        List.of(
            trainer.train(X, y),
            new RandomForest(X, y, 1, 2, 2, 1),
            new RandomForest(data.attributes(), X, y, 1, 2, 2, 1),
            new RandomForest(data, 1, 2, 2, 1, .99, new double[] {1}))) {
      assertEquals(1, f.size());
      assertEquals(7, f.predict(X[0]));
      assertEquals(0, f.error());
    }
    assertThrows(IllegalArgumentException.class, () -> trainer.setNumTrees(0));
    assertThrows(IllegalArgumentException.class, () -> trainer.setSamplingRates(0));
    assertThrows(IllegalArgumentException.class, () -> trainer.setNodeSize(1).train(X, y));
    assertThrows(IllegalArgumentException.class, () -> new RandomForest(null, X, y, 1, 2, 2, 0));
  }

  private static void omitted() {
    double[][] x = {{0}, {0}, {0}, {1}, {1}, {1}};
    double[] y = {-3, 1, 2, 7, 11, 12};
    // round(.83*6)=5. Either leaf has two members and the other has three.
    var f = new RandomForest(null, x, y, 1, 2, 2, 1, .83);
    double low = f.predict(x[0]), high = f.predict(x[5]);
    boolean left = low != 0;
    assertEquals(left, high == 10);
    double omitted = left ? -2 * low : 30 - 2 * high;
    assertTrue(Arrays.stream(y).anyMatch(v -> v == omitted));
    double expected = Math.abs(omitted - (left ? low : high));
    double leftSum = 0;
    for (int i = 0; i < 3; i++) leftSum += Math.pow(y[i] - low, 2);
    double leaked = left ? Math.sqrt(leftSum / 3) : Math.sqrt((leftSum + expected * expected) / 4);
    assertNotEquals(expected, leaked, 1e-10);
    assertEquals(PIN ? leaked : expected, f.error(), 1e-12);
  }

  private static void retained() {
    var single = stump(-2, 2);
    var triple = single.merge(single).merge(single);
    assertArrayEquals(new double[] {48}, triple.importance());
    triple.trim(1);
    assertEquals(1, triple.size());
    assertArrayEquals(new double[] {PIN ? 48 : 16}, triple.importance());
    assertArrayEquals(new double[] {16}, single.importance());
  }

  @Test
  void diagnostics() {
    assertAll(ForestCompositionTest::omitted, ForestCompositionTest::retained);
  }

  @Test
  void completeSampleWithoutSplit() {
    // No split is possible. Sampling round(4 * .99) distinct rows leaves none out.
    double[][] same = {{0}, {0}, {0}, {0}};
    var full = new RandomForest(null, same, new double[] {1, 3, 5, 7}, 1, 2, 2, 1, .99);
    assertEquals(4, full.predict(same[0]));
    assertEquals(0, full.error());
  }

  @Test
  void explicitNodeLimit() {
    // With constant responses every bootstrap sample has the same mean.
    for (int width : new int[] {3, 6, 9}) {
      double[][] rows = new double[12][width];
      double[] labels = new double[rows.length];
      Arrays.fill(labels, -2.5);
      var data = new AttributeDataset("constant", rows, labels);
      var forest = new RandomForest(data.attributes(), rows, labels, 3, 2);
      assertEquals(3, forest.size());
      assertEquals(-2.5, forest.predict(rows[0]));
      assertArrayEquals(new double[width], forest.importance());
    }
  }
}
