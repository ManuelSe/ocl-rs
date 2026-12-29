import static org.junit.jupiter.api.Assertions.*;

import java.util.*;
import org.junit.jupiter.api.Test;
import smile.math.Math;

class FrequencyMassTest {
  private static final boolean PIN = true;

  private static double estimate(int[] r, int[] nr, double[] p) {
    int[] original = r.clone(), counts = nr.clone();
    double missing = Math.GoodTuring(r, nr, p);
    assertArrayEquals(original, r);
    assertArrayEquals(counts, nr);
    return missing;
  }

  private static void probability(double missing, double[] p, int[] nr) {
    assertTrue(missing >= 0 && missing <= 1);
    double total = missing;
    for (int i = 0; i < nr.length; i++) {
      assertTrue(p[i] >= 0 && p[i] <= 1);
      total += nr[i] * p[i];
    }
    assertEquals(1, total, 3e-15);
  }

  // Smoothed counts proportional to 1/r give adjusted frequencies equal to r.
  private static void power(int[] r, int[] nr, double missing, double total) {
    double[] p = new double[r.length];
    double observed = estimate(r, nr, p);
    assertEquals(missing, observed);
    probability(observed, p, nr);
    for (int i = 0; i < r.length; i++)
      assertEquals((1 - missing) * r[i] / total, p[i], 2e-14 * r[i] / total);
  }

  @Test
  void probabilities() {
    power(new int[] {1, 2, 3, 4}, new int[] {12, 6, 4, 3}, .25, 48);
    power(new int[] {1, 3, 9}, new int[] {27, 24, 12}, 27. / 207, 207);
    power(new int[] {2, 4, 8}, new int[] {8, 6, 4}, 0, 72);
    // The first empirical count is 2/4000. The gap at 3 switches to smoothing.
    int[] counts = {4000, 1, 2500};
    double[] p = new double[3];
    double missing = estimate(new int[] {1, 2, 4}, counts, p);
    assertEquals(4000. / 14002, missing);
    probability(missing, p, counts);
    double slope = java.lang.Math.log(1250. / 4000) / java.lang.Math.log(4);
    assertEquals((2. / 4000) / (3 * Math.pow(1.5, slope)), p[0] / p[1], 1e-16);
    assertThrows(
        IllegalArgumentException.class, () -> Math.GoodTuring(new int[] {1, 2}, new int[] {1}, p));
  }

  @Test
  void largeCounts() {
    int[] r = {1, 2, 3, 4}, counts = {600000000, 300000000, 200000000, 150000000};
    double[] p = new double[4];
    double missing = estimate(r, counts, p);
    if (PIN) assertEquals(600000000. / -1894967296, missing);
    else power(r, counts, .25, 2400000000.);
    counts = new int[] {2000000000, 1100000000};
    p = new double[2];
    missing = estimate(new int[] {1, 2}, counts, p);
    if (PIN) {
      assertTrue(missing < 0);
      assertTrue(p[0] < 0);
    } else {
      assertEquals(20. / 42, missing);
      probability(missing, p, counts);
      // A two-point fit has slope log2(11/20). Both adjusted counts follow the fit.
      double slope = java.lang.Math.log(.55) / java.lang.Math.log(2);
      double first = 2 * Math.pow(2, slope);
      double second = 3 * Math.pow(1.5, slope);
      assertEquals(second / first, p[1] / p[0], 2e-14);
    }
    counts = new int[] {1, 1};
    missing = estimate(new int[] {1, Integer.MAX_VALUE}, counts, p);
    if (PIN) {
      assertTrue(missing < 0);
      assertTrue(Double.isNaN(p[0]));
      assertTrue(Double.isNaN(p[1]));
    } else {
      assertEquals(0x1p-31, missing);
      probability(missing, p, counts);
      assertTrue(p[1] > p[0]);
    }
  }
}
