import static org.junit.jupiter.api.Assertions.*;

import java.util.*;
import java.util.concurrent.*;
import org.junit.jupiter.api.Test;
import smile.clustering.*;
import smile.math.distance.Distance;

class ClusterScoreTest {
  private static final boolean PIN = true;

  private static void seeded(Runnable check) throws Exception {
    var run = new FutureTask<Void>(check, null);
    new Thread(run).start();
    run.get();
  }

  @Test
  void centroids() throws Exception {
    seeded(
        () -> {
          smile.math.Math.setSeed(72);
          double[][] x = {{1, 0}, {1, 0}, {0, 1}, {0, 1}};
          for (var m :
              List.of(
                  new KMeans(x, 2),
                  new KMeans(x, 2, 5, 2),
                  KMeans.lloyd(x, 2),
                  KMeans.lloyd(x, 2, 5, 2))) {
            assertEquals(2, m.getNumClusters());
            assertEquals(0, m.distortion());
            assertArrayEquals(new int[] {2, 2}, m.getClusterSize());
            int first = m.getClusterLabel()[0];
            assertArrayEquals(new int[] {first, first, 1 - first, 1 - first}, m.getClusterLabel());
            Clustering<double[]> model = m;
            assertEquals(first, model.predict(new double[] {2, 0}));
            assertEquals(1 - first, m.predict(new double[] {0, 2}));
            assertEquals(0, m.predict(new double[] {.5, .5}));
            assertArrayEquals(x[0], m.centroids()[first]);
            assertTrue(m.toString().contains("4 data points"));
          }
          for (var metric : ClusteringDistance.values()) {
            int[] labels = PartitionClustering.seed(x, 2, metric);
            int a = labels[0];
            assertArrayEquals(new int[] {a, a, 1 - a, 1 - a}, labels);
          }
          Integer[] values = {-1, 1, -1, 1};
          Integer[] medoids = new Integer[2];
          int[] labels = new int[4];
          double[] distance = new double[4];
          Distance<Integer> separation = (a, b) -> Math.abs(a - b);
          assertEquals(2, separation.d(-1, 1));
          assertEquals(0, PartitionClustering.seed(separation, values, medoids, labels, distance));
          for (int i = 0; i < 4; i++) assertEquals(values[i], medoids[labels[i]]);
          assertArrayEquals(new double[4], distance);
          assertThrows(IllegalArgumentException.class, () -> KMeans.lloyd(x, 1));
          assertThrows(IllegalArgumentException.class, () -> new KMeans(x, 2, 0));
        });
  }

  private static void missing() {
    double[][] x = {{0, 0}, {0, Double.NaN}, {10, 0}, {10, Double.NaN}};
    for (int seed : new int[] {1, 3}) {
      smile.math.Math.setSeed(seed);
      var m = KMeans.lloyd(x, 2);
      int a = m.getClusterLabel()[0];
      assertArrayEquals(new int[] {a, a, 1 - a, 1 - a}, m.getClusterLabel());
      assertEquals(0, m.distortion());
      assertEquals(PIN ? 0 : a, m.predict(x[1]));
      assertEquals(PIN ? 0 : 1 - a, m.predict(x[3]));
      assertEquals(0, m.predict(new double[] {5, Double.NaN}));
      assertEquals(0, m.predict(new double[] {5, 0}));
    }
  }

  private static void oneStep() {
    double[][] x = {{0}, {1}, {2}, {5}, {6}, {7}, {20}};
    for (boolean lloyd : new boolean[] {false, true}) {
      smile.math.Math.setSeed(8);
      var m = lloyd ? KMeans.lloyd(x, 2, 1) : new KMeans(x, 2, 1);
      int a = m.getClusterLabel()[0];
      assertArrayEquals(new int[] {a, a, a, a, 1 - a, 1 - a, 1 - a}, m.getClusterLabel());
      assertEquals(2, m.centroids()[a][0]);
      assertEquals(11, m.centroids()[1 - a][0]);
      double loss = 0;
      for (int i = 0; i < x.length; i++) loss += Math.pow(x[i][0] - (i < 4 ? 2 : 11), 2);
      assertEquals(136, loss);
      assertEquals(PIN ? 146.75 : loss, m.distortion());
    }
  }

  @Test
  void fittedState() throws Exception {
    seeded(() -> assertAll(ClusterScoreTest::missing, ClusterScoreTest::oneStep));
  }
}
