import static com.actelion.research.chem.conf.TorsionDetail.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.conf.TorsionProfileAccess;
import java.util.*;
import org.junit.jupiter.api.Test;

class TorsionProfileTest {
  private record Domain(int type, int period, boolean mirror) {
    int representative(int angle) {
      int a = angle % period;
      return mirror ? Math.min(a, period - a) : a;
    }
  }

  private static final List<Domain> DOMAINS =
      List.of(
          new Domain(SYMMETRY_C1C1_OR_C1D1, 360, false),
          new Domain(SYMMETRY_C1D2, 180, false),
          new Domain(SYMMETRY_D1D1, 360, true),
          new Domain(SYMMETRY_D1D2_OR_D2D2, 180, true));

  private record Peak(int center, int low, int high, int weight) {}

  private static TorsionProfileAccess profile(Domain d, List<Peak> peaks) {
    int n = peaks.size();
    short[] angles = new short[n], weights = new short[n];
    short[][] ranges = new short[n][2];
    for (int i = 0; i < n; i++) {
      Peak p = peaks.get(i);
      angles[i] = (short) p.center;
      ranges[i][0] = (short) p.low;
      ranges[i][1] = (short) p.high;
      weights[i] = (short) p.weight;
    }
    int count = d.mirror ? d.period / 10 + 1 : d.period / 5;
    byte[] bins = new byte[count];
    for (int i = 0; i < count; i++) bins[i] = (byte) (127 - i);
    return new TorsionProfileAccess(d.type, angles, ranges, weights, bins);
  }

  // Enumerate candidate output angles in degrees, folding each back to one input peak.
  private static void check(Domain d, List<Peak> peaks, TorsionProfileAccess p) {
    short[] a = p.angles(), w = p.frequencies();
    short[][] r = p.ranges();
    assertEquals(a.length, w.length);
    assertEquals(a.length, r.length);
    int i = 0;
    for (int deg = 0; deg < 360; deg++) {
      for (Peak source : peaks) {
        if (d.representative(deg) != source.center) continue;
        boolean reflected = deg % d.period != source.center;
        int left = source.center - source.low, right = source.high - source.center;
        assertEquals(deg, a[i]);
        assertEquals(source.weight, w[i]);
        assertArrayEquals(
            new short[] {
              (short) (deg - (reflected ? right : left)), (short) (deg + (reflected ? left : right))
            },
            r[i]);
        i++;
      }
    }
    assertEquals(i, a.length);
  }

  private static void bins(Domain d, TorsionProfileAccess p) {
    byte[] actual = p.bins();
    assertEquals(72, actual.length);
    for (int i = 0; i < 72; i++) assertEquals(127 - d.representative(i * 5) / 5, actual[i]);
  }

  @Test
  void orbits() {
    for (Domain d : DOMAINS) {
      int end = d.mirror ? d.period / 2 : d.period - 8;
      for (int mask = 0; mask < 4; mask++) {
        var peaks = new ArrayList<Peak>();
        boolean zero = (mask & 1) != 0, upper = (mask & 2) != 0;
        if (zero) peaks.add(new Peak(0, -4, 4, 11));
        peaks.add(new Peak(22, 18, 29, 23));
        peaks.add(new Peak(68, 60, 71, 77 - (zero ? 11 : 0) - (upper ? 19 : 0)));
        if (upper) peaks.add(new Peak(end, end - 3, end + 3, 19));
        var p = profile(d, peaks);
        check(d, peaks, p);
        bins(d, p);
      }
    }
  }

  @Test
  void inverse() {
    Domain full = DOMAINS.get(0);
    var peaks = List.of(new Peak(23, 15, 28, 31), new Peak(239, 233, 250, 69));
    var input = profile(full, peaks);
    var inverse = new TorsionProfileAccess(input);
    check(full, List.of(new Peak(121, 110, 127, 69), new Peak(337, 332, 345, 31)), inverse);
    var twice = new TorsionProfileAccess(inverse);
    check(full, peaks, twice);
    bins(full, twice);
    check(full, peaks, input);
    bins(full, input);
  }

  @Test
  void span() {
    for (Domain d : DOMAINS) {
      for (int gap = 14; gap <= 16; gap++) {
        var source = List.of(new Peak(31, 25, 35, 25), new Peak(31 + gap, 28 + gap, 39 + gap, 75));
        var p = profile(d, source);
        // For gaps 14 and 15 the weighted centers are 41.5 and 42.25 degrees.
        var expected = gap > 15 ? source : List.of(new Peak(42, 25, 39 + gap, 100));
        for (int i = 0; i < 2; i++) {
          p.merge(15);
          check(d, expected, p);
          bins(d, p);
        }
      }
    }
  }

  @Test
  void mirrorMerges() {
    for (Domain d : DOMAINS) {
      if (!d.mirror) continue;
      int end = d.period / 2;
      for (boolean upper : new boolean[] {false, true}) {
        int angle = upper ? end - 4 : 4, center = upper ? end : 0;
        Peak near = new Peak(angle, angle - 3, angle + 3, 25), middle = new Peak(45, 39, 49, 75);
        var source = upper ? List.of(middle, near) : List.of(near, middle);
        // The reflected partner adds 25 to the original 100. Weights are 50/125 and 75/125.
        Peak merged = new Peak(center, center - 7, center + 7, 40),
            other = new Peak(45, 39, 49, 60);
        for (int span : new int[] {7, 8, 9}) {
          var p = profile(d, source);
          p.merge(span);
          check(d, span < 8 ? source : upper ? List.of(other, merged) : List.of(merged, other), p);
          bins(d, p);
        }
      }
    }
  }

  @Test
  void mergeBelowTurn() {
    for (Domain d : DOMAINS) {
      if (d.mirror) continue;
      int turn = d.period;
      var source = List.of(new Peak(2, 1, 7, 25), new Peak(turn - 4, turn - 9, turn + 1, 75));
      var p = profile(d, source);
      p.merge(6);
      // Weighted center is 2.5 degrees before the period, rounded toward increasing angles.
      check(d, List.of(new Peak(turn - 2, turn - 9, turn + 7, 100)), p);
      bins(d, p);
    }
  }
}
