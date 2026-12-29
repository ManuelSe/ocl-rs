import static com.actelion.research.calc.statistics.median.MedianStatisticFunctions.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.statistics.median.*;
import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class RankSummaryTest {
  private static final boolean PIN = true;

  @Test
  void ranks() {
    // Average the neighbouring values at an integral rank, select the ceiling rank otherwise.
    for (int n = 1; n <= 16; n++) {
      double[] a = new double[n];
      float[] f = new float[n];
      List<Double> ds = new ArrayList<>();
      List<Integer> is = new ArrayList<>();
      List<Long> ls = new ArrayList<>();
      for (int i = 0; i < n; i++) {
        int v = 2 * i * i - 12;
        a[i] = v;
        f[i] = v;
        ds.add((double) v);
        is.add(v);
        ls.add((long) v);
      }
      for (int k = 1; k <= 7; k++) {
        int position = n * k;
        int left = (position - 1) / 8, right = position / 8;
        double expected = left * left + right * right - 12;
        double q = k / 8.;
        assertEquals(expected, getPercentileFromSorted(a, q));
        assertEquals(expected, getPercentileFromSorted(f, q));
        assertEquals(expected, getPercentileFromSorted(ds, q));
        assertEquals(expected, getPercentileFromSortedInt(is, q));
        assertEquals(expected, getPercentileFromSortedLong(ls, q));
      }
    }
    // Preserve the historical dtype-specific handling of a fractional midpoint.
    assertEquals(1.5, getPercentileFromSortedInt(List.of(1, 2), .5));
    assertEquals(1, getPercentileFromSortedLong(List.of(1L, 2L), .5));
    assertEquals(-1, getPercentileFromSortedLong(List.of(-2L, -1L), .5));
  }

  @Test
  void summaries() {
    int[] raw = {10, 1, 7, 2};
    var fromArray = getMedianForInteger(raw);
    assertArrayEquals(new int[] {10, 1, 7, 2}, raw);
    var input = new ArrayList<>(List.of(10, 1, 7, 2));
    var fromList = getMedianForInteger(input);
    assertEquals(List.of(1, 2, 7, 10), input);
    for (var m : List.of(fromArray, fromList)) {
      assertEquals(1, m.min);
      assertEquals(10, m.max);
      assertEquals(4, m.size);
      assertEquals(2, m.lowerQuartile);
      assertEquals(5, m.median);
      assertEquals(9, m.upperQuartile);
      assertEquals(7, m.range());
      assertEquals("2\t5\t9", m.toString());
    }
    var longs = new ArrayList<>(List.of(10L, 2L, 4L, 8L));
    var lm = getMedianForLong(longs);
    assertEquals(List.of(2L, 4L, 8L, 10L), longs);
    assertEquals(4, lm.size);
    assertEquals(6, lm.range());
    assertEquals("3\t6\t9", lm.toString());
    var original = List.of(10., 1., 7., 2.);
    var m = getMedianForDouble(original);
    assertEquals(7, m.range());
    assertEquals(4, m.size);
    assertEquals(1.5, m.lowerQuartile);
    assertEquals(4.5, m.median);
    assertEquals(8.5, m.upperQuartile);
    assertNull(getMedianForDouble(List.of()));
    var d = new ModelMedianDouble(new ModelMedianDouble(1.5, 4.5, 8.5, 13, 4));
    var f = new ModelMedianFloat(new ModelMedianFloat(1.5f, 4.5f, 8.5f, 13, 4));
    assertEquals(7, f.range());
    assertEquals(13, d.id);
    assertEquals(13, f.id);
    assertEquals(4, d.size);
    assertEquals(4, f.size);
    assertEquals("1.5000\t4.5000\t8.5000", m.toString());
    assertEquals(m.toString(), d.toString());
    assertEquals(d.toString(), f.toString());
    String table = ModelMedianDouble.toString(List.of(d));
    assertEquals(table, ModelMedianFloat.toString(List.of(f)));
    assertTrue(table.contains("4.50"));
  }

  @Test
  void connected() throws Exception {
    var chain = new SmilesParser().parseMolecule("CCCC");
    chain.ensureHelperArrays(Molecule.cHelperCIP);
    var distance = ExtendedMoleculeFunctions.getTopologicalDistanceMatrix(chain);
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < 4; j++) assertEquals(Math.abs(i - j), distance[i][j]);
    assertEquals(
        2,
        ExtendedMoleculeFunctions.getMedianTopologicalDistance(
            distance, new int[] {0}, new int[] {1, 2}));
    assertEquals(
        0,
        ExtendedMoleculeFunctions.getMedianTopologicalDistance(
            distance, new int[] {3}, new int[] {3}));
  }

  private static void disconnected() throws Exception {
    var parts = new SmilesParser().parseMolecule("CC.O");
    parts.ensureHelperArrays(Molecule.cHelperCIP);
    int[][] distance = ExtendedMoleculeFunctions.getTopologicalDistanceMatrix(parts);
    assertArrayEquals(new int[] {-1, -1, 0}, distance[2]);
    for (int[] atoms : new int[][] {{0}, {1}, {0, 1}, {1, 0}}) {
      assertEquals(
          PIN ? 0 : -1,
          ExtendedMoleculeFunctions.getMedianTopologicalDistance(distance, atoms, new int[] {2}));
      assertEquals(
          PIN ? 0 : -1,
          ExtendedMoleculeFunctions.getMedianTopologicalDistance(distance, new int[] {2}, atoms));
    }
  }

  private static void slices() {
    double[] d = {0, 10, 20, 100};
    float[] f = {0, 10, 20, 100};
    assertEquals(PIN ? 55 : 15, getPercentileFromSorted(d, .5, 1, 2));
    assertEquals(PIN ? 55 : 15, getPercentileFromSorted(f, .5, 1, 2));
    assertEquals(20, getPercentileFromSorted(d, .5, 1, 3));
    assertEquals(20, getPercentileFromSorted(f, .5, 1, 3));
    if (PIN) {
      assertThrows(
          ArrayIndexOutOfBoundsException.class, () -> getPercentileFromSorted(d, .5, 2, 2));
      assertThrows(
          ArrayIndexOutOfBoundsException.class, () -> getPercentileFromSorted(f, .5, 2, 2));
    } else {
      assertEquals(60, getPercentileFromSorted(d, .5, 2, 2));
      assertEquals(60, getPercentileFromSorted(f, .5, 2, 2));
    }
  }

  private static void extremes() {
    for (int v : new int[] {-13, -1, 0, 7}) {
      assertEquals(PIN && v < 0 ? v + 1 : v, getMedianForInteger(new int[] {v}).median);
      assertEquals(
          PIN && v < 0 ? v + 1 : v, getMedianForLong(new ArrayList<>(List.of((long) v))).median);
    }
    assertEquals(
        PIN ? -1 : Integer.MAX_VALUE,
        getPercentileFromSortedInt(List.of(Integer.MAX_VALUE, Integer.MAX_VALUE), .5));
    assertEquals(
        PIN ? -1 : (double) Long.MAX_VALUE,
        getPercentileFromSortedLong(List.of(Long.MAX_VALUE, Long.MAX_VALUE), .5));
    assertEquals(
        PIN ? Double.POSITIVE_INFINITY : Double.MAX_VALUE,
        getPercentileFromSorted(List.of(Double.MAX_VALUE, Double.MAX_VALUE), .5));
    assertEquals(
        PIN ? Double.POSITIVE_INFINITY : Double.MAX_VALUE,
        getPercentileFromSorted(new double[] {Double.MAX_VALUE, Double.MAX_VALUE}, .5));
    assertEquals(
        PIN ? Double.POSITIVE_INFINITY : Float.MAX_VALUE,
        getPercentileFromSorted(new float[] {Float.MAX_VALUE, Float.MAX_VALUE}, .5));
    long beyond = (1L << 53) + 1;
    assertEquals(
        PIN ? beyond - 1 : beyond, getMedianForLong(new ArrayList<>(List.of(beyond))).median);
    assertEquals(0, getPercentileFromSortedLong(List.of(Long.MIN_VALUE, Long.MAX_VALUE), .5));
    assertEquals(
        Double.MIN_VALUE,
        getPercentileFromSorted(new double[] {Double.MIN_VALUE, Double.MIN_VALUE}, .5));
  }

  @Test
  void midpointAndSign() {
    assertAll(RankSummaryTest::slices, RankSummaryTest::disconnected, RankSummaryTest::extremes);
  }
}
