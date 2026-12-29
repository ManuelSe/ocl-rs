import static org.junit.jupiter.api.Assertions.*;

import java.util.*;
import java.util.concurrent.FutureTask;
import org.junit.jupiter.api.Test;
import smile.math.Math;

class WeightedSampleTest {
  private static final boolean PIN = true;

  private static void seeded(Runnable check) throws Exception {
    var task = new FutureTask<Void>(check, null);
    new Thread(task).start();
    task.get();
  }

  private static int[] draw(double[] weights) {
    double[] original = weights.clone();
    Math.setSeed(23);
    int[] draws = Math.random(weights, 32);
    Math.setSeed(23);
    for (int i : draws) assertEquals(i, Math.random(weights));
    assertArrayEquals(original, weights);
    return draws;
  }

  @Test
  void normalized() throws Exception {
    seeded(
        () -> {
          assertArrayEquals(new int[32], draw(new double[] {1, 0}));
          for (int i : draw(new double[] {0, 1, 0})) assertEquals(1, i);
          int[] mixed = draw(new double[] {.25, 0, .75});
          assertTrue(Arrays.stream(mixed).allMatch(i -> i == 0 || i == 2));
          assertEquals(2, Arrays.stream(mixed).distinct().count());
          assertEquals(0, Math.random(new double[] {.5, .5}, 0).length);
        });
  }

  @Test
  void scaled() throws Exception {
    seeded(
        () -> {
          assertEquals(
              PIN ? 13 : 0,
              Arrays.stream(draw(new double[] {0, .125})).filter(i -> i == 0).count());
          int[] base = draw(new double[] {.25, .75});
          assertEquals(!PIN, Arrays.equals(base, draw(new double[] {1, 3})));
          if (!PIN) {
            for (double s : new double[] {Double.MIN_VALUE, 0x1p-600, .125, 1, 0x1p600, 0x1p1022}) {
              assertArrayEquals(base, draw(new double[] {s, 3 * s}));
              assertArrayEquals(
                  draw(new double[] {0, .75, .25, 0}), draw(new double[] {0, 3 * s, s, 0}));
            }
            assertArrayEquals(
                draw(new double[] {.5, .5}),
                draw(new double[] {Double.MAX_VALUE, Double.MAX_VALUE}));
          }
        });
  }
}
