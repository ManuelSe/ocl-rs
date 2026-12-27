import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.ArrayUtils;
import java.text.DecimalFormat;
import java.text.DecimalFormatSymbols;
import java.util.*;
import org.junit.jupiter.api.Test;

class ArrayUtilityTest {
  private static final boolean PIN = true;

  @Test
  void membership() {
    for (int n = 1; n <= 5; n++) {
      int[] a = new int[n];
      for (int i = 0; i < n; i++) a[i] = i;
      for (int i = 0; i < n; i++) {
        int[] b = a.clone();
        b[i] = -1;
        assertFalse(ArrayUtils.equals(a, b));
        assertEquals(PIN, ArrayUtils.contains(List.of(b), a));
        assertTrue(ArrayUtils.contains(List.of(b, a.clone()), a));
      }
    }
  }

  @Test
  void matches() {
    assertTrue(ArrayUtils.equals(null, null));
    assertFalse(ArrayUtils.equals(new int[0], null));
    assertFalse(ArrayUtils.equals(null, new int[0]));
    assertFalse(ArrayUtils.equals(new int[1], new int[0]));
    assertTrue(ArrayUtils.equals(new int[] {-1, 0}, new int[] {-1, 0}));
    assertTrue(ArrayUtils.contains(List.of(new int[0]), new int[0]));
    assertFalse(ArrayUtils.contains(List.of(new int[1]), new int[0]));
    assertFalse(ArrayUtils.contains(List.of(), new int[0]));
    assertThrows(NullPointerException.class, () -> ArrayUtils.contains(List.of(new int[0]), null));
    assertThrows(NullPointerException.class,
        () -> ArrayUtils.contains(Collections.singletonList(null), new int[0]));
    assertFalse(ArrayUtils.isOverlap(new int[] {2, 7}, new int[] {1, 3}));
    assertTrue(ArrayUtils.isOverlap(new int[] {2, 7}, new int[] {3, 7}));
  }

  @Test
  void longShifts() {
    for (int step : new int[] {-4, -7, Integer.MIN_VALUE, Integer.MAX_VALUE}) {
      int[] a = {0, 1, 2};
      if (PIN) {
        assertThrows(ArrayIndexOutOfBoundsException.class, () -> ArrayUtils.shift(a, step));
        assertArrayEquals(new int[] {0, 1, 2}, a);
      } else {
        ArrayUtils.shift(a, step);
        for (int i = 0; i < a.length; i++) assertEquals(Math.floorMod((long) i + step, 3), a[i]);
      }
    }
  }

  @Test
  void rotations() {
    ArrayUtils.shift(new int[0], -5);
    for (int n = 1; n <= 12; n++)
      for (int step = -n; step <= n; step++) {
        int[] a = new int[n];
        for (int i = 0; i < n; i++) a[i] = i;
        ArrayUtils.shift(a, step);
        for (int i = 0; i < n; i++) assertEquals(Math.floorMod(i + step, n), a[i]);
        ArrayUtils.shift(a, -step);
        for (int i = 0; i < n; i++) assertEquals(i, a[i]);
      }
  }

  @Test
  void rows() {
    assertEquals(PIN ? -2 : 7, ArrayUtils.max(new int[][] {{-2}, {-3, 7}}));
    for (int[][] matrix : new int[][][] {{{}, {}}, {{-9, -7}, {-1}}, {{}, {-4}}}) {
      if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> ArrayUtils.max(matrix));
      else assertEquals(Arrays.stream(matrix).flatMapToInt(Arrays::stream).max().orElse(0),
          ArrayUtils.max(matrix));
    }
  }

  @Test
  void aggregates() {
    int[] a = {-5, -1, -12};
    assertEquals(-1, ArrayUtils.max(a));
    assertEquals(-12, ArrayUtils.min(a));
    assertEquals(-18, ArrayUtils.sum(a));
    assertEquals(0, ArrayUtils.max(new int[0][]));
    assertEquals(0, ArrayUtils.max(new int[0]));
    assertEquals(-1, ArrayUtils.max(new int[][] {a, {-3, -5, -9}}));
    assertEquals(-1, ArrayUtils.max(new float[] {-1, -5}));
    assertEquals(Integer.MIN_VALUE, ArrayUtils.sum(new int[] {Integer.MAX_VALUE, 1}));
    assertEquals(0.0, ArrayUtils.sum(new double[] {1e20, 1, -1e20}));
    assertTrue(Double.isNaN(ArrayUtils.max(new double[] {Double.NaN, 1})));
    assertEquals(-0.0, ArrayUtils.min(new double[] {0.0, -0.0}));
  }

  @Test
  void conversions() {
    int[] a = {1, 0, 1};
    List<Integer> list = ArrayUtils.toList(a);
    assertArrayEquals(a, ArrayUtils.toIntArray(list));
    ArrayUtils.toList(new int[] {3}, list);
    assertEquals(List.of(1, 0, 1, 3), list);
    boolean[] bits = {true, true, false};
    assertArrayEquals(bits, ArrayUtils.toBoolean(a, 3));
    assertArrayEquals(bits, ArrayUtils.toBoolean(ArrayUtils.toList(a), 3));
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> ArrayUtils.toBoolean(a, 1));
    ArrayUtils.set(a, 2);
    assertArrayEquals(new int[] {2, 2, 2}, a);
    ArrayUtils.set(bits, false);
    assertArrayEquals(new boolean[3], bits);
    assertEquals(List.of(2L, 1L), ArrayUtils.toList(new Long[] {2L, 1L}));
    String[] x = {"one", null};
    assertArrayEquals(x, ArrayUtils.toStringArray(ArrayUtils.toList(x)));
    assertArrayEquals(new byte[] {-128, 127}, ArrayUtils.toByteArray(List.of((byte) -128, (byte) 127)));
    assertNull(ArrayUtils.parseSingleDigitString(null));
    assertArrayEquals(new int[] {0, 2, 4}, ArrayUtils.parseSingleDigitString("024"));
    assertThrows(NumberFormatException.class, () -> ArrayUtils.parseSingleDigitString("-1"));
  }

  @Test
  void indicesAndText() {
    int[] a = {1, 2, 1};
    byte[] b = {1, 2, 1};
    assertEquals(0, ArrayUtils.indexOf(a, 1));
    assertEquals(2, ArrayUtils.indexOf(a, 1, 1));
    assertEquals(-1, ArrayUtils.indexOf(a, 1, 3));
    assertEquals(0, ArrayUtils.indexOf(b, (byte) 1));
    assertEquals(2, ArrayUtils.indexOf(b, (byte) 1, 1));
    assertEquals(1, ArrayUtils.indexOf(new Object[] {"a", "b"}, new String("b")));
    assertEquals("[1, 2, 1]", ArrayUtils.toString(a));
    assertEquals("[1, 2, 1]", ArrayUtils.toString(b));
    assertEquals("[-0.0, NaN]", ArrayUtils.toString(new double[] {-0.0, Double.NaN}));
    assertEquals("[1.0]", ArrayUtils.toString(new float[] {1}));
    assertEquals("[a, null]", ArrayUtils.toString(new Object[] {"a", null}));
    var df = new DecimalFormat("0.00", DecimalFormatSymbols.getInstance(Locale.ROOT));
    assertEquals("[1.00, 1.25]", ArrayUtils.toString(new double[] {1, 1.25}, df));
  }

  @Test
  void copies() {
    assertNotNull(new ArrayUtils());
    assertNull(ArrayUtils.copy("text"));
    assertNull(ArrayUtils.resize(1, 3));
    var original = new int[][] {{1}, {2}};
    var copy = (int[][]) ArrayUtils.copy(original);
    assertNotSame(original, copy);
    assertSame(original[1], copy[1]);
    assertArrayEquals(new int[] {1, 0}, (int[]) ArrayUtils.resize(original[0], 2));
    double[] a = {1, 2, 3, 4};
    for (int i = 0; i <= 4; i++)
      for (int n = 0; i + n <= 4; n++) {
        var result = ArrayUtils.cut(a, i, n);
        assertEquals(4 - n, result.length);
        for (int k = 0; k < result.length; k++) assertEquals(k < i ? k + 1 : k + 1 + n, result[k]);
      }
  }

  @Test
  void permutations() {
    for (int n = 0; n < 25; n++) {
      int[] a = java.util.stream.IntStream.range(0, n).toArray();
      int[] b = a.clone();
      int[] c = a.clone();
      ArrayUtils.shuffle(b, new Random(31));
      ArrayUtils.shuffle(c, new Random(31));
      assertArrayEquals(b, c);
      Arrays.sort(c);
      assertArrayEquals(a, c);
      ArrayUtils.shuffle(b);
      Arrays.sort(b);
      assertArrayEquals(a, b);
      Integer[] boxed = Arrays.stream(a).boxed().toArray(Integer[]::new);
      ArrayUtils.shuffle(boxed);
      Arrays.sort(boxed);
      assertArrayEquals(a, ArrayUtils.toIntArray(Arrays.asList(boxed)));
    }
  }
}
