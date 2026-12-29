import static org.junit.jupiter.api.Assertions.*;

import java.util.*;
import java.util.concurrent.FutureTask;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;
import smile.math.Math;
import smile.math.Random;
import smile.math.matrix.Matrix;
import smile.math.random.MersenneTwister;
import smile.math.random.RandomNumberGenerator;
import smile.math.random.UniversalGenerator;
import smile.stat.distribution.GaussianDistribution;

class SamplingContractsTest {
  private static void isolated(Runnable check) throws Exception {
    var run = new FutureTask<Void>(check, null);
    new Thread(run).start();
    run.get();
  }

  private static final int SEED = 324;

  private static int[] indices(int n) {
    return IntStream.range(0, n).toArray();
  }

  private static void permuted(int n) {
    Math.setSeed(SEED);
    int[] order = Math.permutate(n);
    int[] sorted = order.clone();
    Arrays.sort(sorted);
    assertArrayEquals(indices(n), sorted);
    var rng = new Random(SEED);
    assertArrayEquals(order, rng.permutate(n));
    int[] payload = indices(n);
    float[] f = new float[n];
    double[] d = new double[n];
    Object[] tags = new Object[n];
    for (int j : payload) {
      f[j] = j - .5f;
      d[j] = j % 4 - 2.;
      tags[j] = new Object();
    }
    float[] sourceF = f.clone();
    double[] sourceD = d.clone();
    Object[] sourceTags = tags.clone();
    Math.setSeed(SEED);
    Math.permutate(payload);
    Math.setSeed(SEED);
    Math.permutate(f);
    Math.setSeed(SEED);
    Math.permutate(d);
    Math.setSeed(SEED);
    Math.permutate(tags);
    assertArrayEquals(order, payload);
    for (int j : indices(n)) {
      assertEquals(order[j] - .5f, f[j]);
      assertEquals(order[j] % 4 - 2., d[j]);
      assertSame(sourceTags[order[j]], tags[j]);
    }
    rng.setSeed(SEED);
    rng.permutate(payload = indices(n));
    rng.setSeed(SEED);
    rng.permutate(sourceF);
    rng.setSeed(SEED);
    rng.permutate(sourceD);
    rng.setSeed(SEED);
    rng.permutate(sourceTags);
    assertArrayEquals(order, payload);
    assertArrayEquals(f, sourceF);
    assertArrayEquals(d, sourceD);
    assertArrayEquals(tags, sourceTags);
  }

  @Test
  void pairedRows() throws Exception {
    isolated(
        () -> {
          for (int n : new int[] {0, 1, 2, 3, 17, 65}) permuted(n);
          // Exercise all six row arrangements without prescribing their order.
          Set<String> seen = new HashSet<>();
          for (int seed = 1; seed <= 100; seed++) {
            Math.setSeed(seed);
            seen.add(Arrays.toString(Math.permutate(3)));
          }
          assertEquals(6, seen.size());
        });
  }

  @Test
  void intervals() throws Exception {
    isolated(
        () -> {
          var g = new Random();
          double[] out = new double[80];
          g.setSeed(SEED);
          g.nextDoubles(out);
          Math.setSeed(SEED);
          assertArrayEquals(out, Math.random(out.length));
          Math.setSeed(SEED);
          g.setSeed(SEED);
          for (double d : out) {
            assertTrue(d >= 0 && d < 1);
            assertEquals(d, g.nextDouble());
            assertEquals(d, Math.random());
          }
          double[] scaled = out.clone();
          g.setSeed(SEED);
          g.nextDoubles(scaled, -5, 3);
          Math.setSeed(SEED);
          assertArrayEquals(scaled, Math.random(-5, 3, out.length));
          Math.setSeed(SEED);
          g.setSeed(SEED);
          for (int i : indices(out.length)) {
            assertEquals(-5 + 8 * out[i], scaled[i]);
            assertEquals(scaled[i], g.nextDouble(-5, 3));
            assertEquals(scaled[i], Math.random(-5, 3));
          }
          Math.setSeed(SEED);
          g.setSeed(SEED);
          for (int i = 0; i < 150; i++) {
            int a = Math.randomInt(7);
            assertEquals(a, g.nextInt(7));
            assertTrue(0 <= a && a < 7);
            int b = Math.randomInt(-8, 11);
            assertEquals(b, g.nextInt(19) - 8);
            assertTrue(-8 <= b && b < 11);
          }
          var fresh = new Random(SEED);
          g.setSeed(SEED);
          assertEquals(fresh.nextInt(), g.nextInt());
          assertEquals(fresh.nextLong(), g.nextLong());
        });
  }

  private static void replay(RandomNumberGenerator g) {
    double[] x = new double[12];
    g.setSeed(SEED);
    g.nextDoubles(x);
    g.setSeed(SEED);
    for (double v : x) {
      assertEquals(v, g.nextDouble());
      assertTrue(v >= 0 && v < 1);
    }
    g.setSeed(SEED);
    int i = g.nextInt();
    long l = g.nextLong();
    int bits = g.next(12);
    g.setSeed(SEED);
    assertEquals(i, g.nextInt());
    assertEquals(l, g.nextLong());
    assertEquals(bits, g.next(12));
    for (int n : new int[] {1, 3, 24, 257})
      for (int j = 0; j < 100; j++) {
        int k = g.nextInt(n);
        assertTrue(0 <= k && k < n);
      }
  }

  @Test
  void generators() {
    var t = new MersenneTwister();
    var u = new UniversalGenerator();
    replay(t);
    replay(u);
    t.setSeed(SEED);
    u.setSeed(SEED);
    assertEquals(new MersenneTwister(SEED).nextInt(), t.nextInt());
    assertEquals(new UniversalGenerator(SEED).nextInt(), u.nextInt());
    t.setSeed((long) SEED);
    u.setSeed((long) SEED);
    var t2 = new MersenneTwister((long) SEED);
    var u2 = new UniversalGenerator((long) SEED);
    assertEquals(t2.nextLong(), t.nextLong());
    assertEquals(u2.nextLong(), u.nextLong());
    assertEquals(t2.next(5), t.next(5));
    assertEquals(u2.next(5), u.next(5));
    assertEquals(t2.nextInt(13), t.nextInt(13));
    assertEquals(u2.nextInt(13), u.nextInt(13));
    double[] x = new double[17], y = x.clone();
    t.nextDoubles(x);
    u.nextDoubles(y);
    for (int i : indices(17)) {
      assertEquals(t2.nextDouble(), x[i]);
      assertEquals(u2.nextDouble(), y[i]);
    }
  }

  @Test
  void normalMatrix() throws Exception {
    isolated(
        () -> {
          Math.setSeed(SEED);
          var z = Matrix.randn(3, 5);
          Math.setSeed(SEED);
          var x = Matrix.randn(3, 5, -2, 4);
          Math.setSeed(SEED);
          var law = new GaussianDistribution(0, 1);
          for (int col = 0; col < 5; col++)
            for (int row = 0; row < 3; row++) {
              double value = law.rand();
              assertTrue(Double.isFinite(value));
              assertEquals(value, z.get(row, col));
              assertEquals(-2 + 4 * value, x.get(row, col));
            }
          Math.setSeed(SEED);
          double[] uniforms = Math.random(64);
          Math.setSeed(SEED);
          for (double p : uniforms) assertEquals(p, law.cdf(law.randInverseCDF()), 5e-9);
        });
  }
}
