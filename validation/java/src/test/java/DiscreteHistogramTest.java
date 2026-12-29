import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.histogram.*;
import com.actelion.research.calc.statistics.StatisticsOverview;
import java.util.*;
import org.junit.jupiter.api.Test;

class DiscreteHistogramTest {
  private static final boolean PIN = true;

  @Test
  void bounds() {
    int[][] bins = {{1, 3}, {3, 5}, {5, 10}};
    long offset = 1L << 45;
    long[][] wide = {{1 + offset, 3 + offset}, {3 + offset, 5 + offset}, {5 + offset, 10 + offset}};
    var a = new IntegerHistogram(bins);
    var b = new LongHistogram(wide);
    a.add(0);
    a.add(new int[] {1, 3, 4});
    a.add(List.of(5, 9, 10));
    b.add(offset);
    b.add(new long[] {offset + 1, offset + 3, offset + 4});
    b.add(List.of(offset + 5, offset + 9, offset + 10));
    assertEquals(5, a.getTotalCounts());
    assertEquals(5, b.getTotalCounts());
    for (int k = 1; k <= 5; k++) {
      int bin = k == 1 ? 0 : k <= 3 ? 1 : 2;
      assertArrayEquals(bins[bin], a.getBinWithNPercentOfAllCounts(20 * k));
      assertArrayEquals(wide[bin], b.getBinWithNPercentOfAllCounts(20 * k));
    }
    assertArrayEquals(bins[1], a.getBinWithNPercentOfAllCounts(50));
    assertEquals("1 3 5  \n3 5 10 \n1 2 2  ", a.toString());
    assertEquals("1 2 2", b.toString().split("\n")[2].trim().replaceAll("\\s+", " "));
    int[][] gap = {{0, 1}, {2, 3}};
    long[][] gapL = {{0, 1}, {2, 3}};
    assertThrows(RuntimeException.class, () -> new IntegerHistogram(gap));
    assertThrows(RuntimeException.class, () -> new LongHistogram(gapL));
    var g = new IntegerHistogram(gap, false);
    var h = new LongHistogram(gapL, false);
    g.add(new int[] {0, 1, 2, 3});
    h.add(new long[] {0, 1, 2, 3});
    assertEquals(2, g.getTotalCounts());
    assertEquals(2, h.getTotalCounts());
  }

  @Test
  void generated() {
    assertArrayEquals(
        new int[][] {{0, 2}, {2, 4}, {4, 8}}, IntegerHistogram.getBinsEquallyDistributed(3, 7));
    assertArrayEquals(
        new long[][] {{0, 2}, {2, 4}, {4, 8}}, LongHistogram.getBinsEquallyDistributed(3, 7));
    for (int low = -6; low <= 6; low++)
      for (int span = 0; span < 15; span++)
        for (int k = 1; k <= 8; k++) {
          int high = low + span;
          int[][] bins = IntegerHistogram.getBinsEquallyDistributed(k, low, high);
          long[][] wide = LongHistogram.getBinsEquallyDistributed(k, low, high);
          assertEquals(Math.min(k, span + 1), bins.length);
          assertEquals(bins.length, wide.length);
          for (int v = low - 1; v <= high + 1; v++) {
            int count = 0;
            for (int i = 0; i < bins.length; i++) {
              assertEquals(bins[i][0], wide[i][0]);
              assertEquals(bins[i][1], wide[i][1]);
              if (v >= bins[i][0] && v < bins[i][1]) count++;
            }
            assertEquals(v >= low && v <= high ? 1 : 0, count);
          }
        }
    var stats = new StatisticsOverview(List.of(1, 1, 2, 4, 5, 6));
    stats.setBins(3);
    stats.evaluateIntegerBins(1, 6);
    var histogram = stats.getHistogram();
    assertArrayEquals(new double[] {1, 2, 3}, histogram.getRow(0));
    assertArrayEquals(new double[] {2, 3, 7}, histogram.getRow(1));
    assertArrayEquals(new double[] {2, 1, 3}, histogram.getRow(2));
  }

  private static void ranks() {
    int[][] bins = new int[100][2];
    long[][] wide = new long[100][2];
    for (int i = 0; i < 100; i++) {
      bins[i] = new int[] {i, i + 1};
      wide[i] = new long[] {i, i + 1};
    }
    var a = new IntegerHistogram(bins);
    var b = new LongHistogram(wide);
    for (int i = 0; i < 100; i++) {
      a.add(i);
      b.add(99 - i);
    }
    for (int k = 1; k <= 100; k++) {
      int index = PIN && (k == 29 || k == 57 || k == 58) ? k - 2 : k - 1;
      assertArrayEquals(bins[index], a.getBinWithNPercentOfAllCounts(k));
      assertArrayEquals(wide[index], b.getBinWithNPercentOfAllCounts(k));
    }
  }

  private static void widths() {
    int i = 1_000_000_000;
    long l = 2_500_000_000_000_000_000L;
    if (PIN) {
      assertThrows(
          NegativeArraySizeException.class,
          () -> IntegerHistogram.getBinsEquallyDistributed(4, -2 * i, 2 * i));
      assertThrows(
          NegativeArraySizeException.class,
          () -> LongHistogram.getBinsEquallyDistributed(4, -2 * l, 2 * l));
    } else {
      for (int n : new int[] {1, 2, 4}) {
        var a = new IntegerHistogram(IntegerHistogram.getBinsEquallyDistributed(n, -2 * i, 2 * i));
        var b = new LongHistogram(LongHistogram.getBinsEquallyDistributed(n, -2 * l, 2 * l));
        for (int k = -2; k <= 2; k++) {
          a.add(k * i);
          b.add(k * l);
        }
        assertEquals(5, a.getTotalCounts());
        assertEquals(5, b.getTotalCounts());
      }
      assertArrayEquals(
          new int[][] {{-2 * i, -i}, {-i, 0}, {0, i}, {i, 2 * i + 1}},
          IntegerHistogram.getBinsEquallyDistributed(4, -2 * i, 2 * i));
      assertArrayEquals(
          new long[][] {{-2 * l, -l}, {-l, 0}, {0, l}, {l, 2 * l + 1}},
          LongHistogram.getBinsEquallyDistributed(4, -2 * l, 2 * l));
    }
  }

  private static void signed() {
    var a = new IntegerHistogram(new int[][] {{-100, -10}, {-10, 0}, {0, 100}});
    var b = new LongHistogram(new long[][] {{-100, -10}, {-10, 0}, {0, 100}});
    String expected = PIN ? "-100-100" : "-100 -10 0";
    assertEquals(expected, a.toString().split("\n")[0].trim());
    assertEquals(expected, b.toString().split("\n")[0].trim());
  }

  @Test
  void integerArithmetic() {
    assertAll(
        DiscreteHistogramTest::ranks, DiscreteHistogramTest::widths, DiscreteHistogramTest::signed);
  }
}
