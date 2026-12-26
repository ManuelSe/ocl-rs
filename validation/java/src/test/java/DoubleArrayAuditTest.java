import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.datamodel.DoubleArray;
import com.actelion.research.util.datamodel.IntArray;
import java.util.List;
import org.junit.jupiter.api.Test;

class DoubleArrayAuditTest {
  private static final boolean PIN = true;

  @Test void primitiveIntegers() {
    int[] input = {Integer.MIN_VALUE, -1, 0, 1, Integer.MAX_VALUE};
    if (PIN) {
      assertThrows(ArrayStoreException.class, () -> new DoubleArray(input));
    } else {
      var fromInts = new DoubleArray(input);
      input[0] = 123;
      assertArrayEquals(new double[]{-2147483648.0, -1, 0, 1, 2147483647.0}, fromInts.get());
      assertEquals(5, fromInts.getValueCount());
    }
  }

  @Test void constructors() {
    var fromList = new DoubleArray(List.of(1.0, 2.0));
    var fromColumn = new DoubleArray(new IntArray(new int[]{1, 2}));
    var raw = new double[]{1, 2};
    var fromDoubles = new DoubleArray(raw);
    raw[0] = 99;
    for (var a : List.of(fromList, fromColumn, fromDoubles)) {
      assertEquals(2, a.size());
      assertEquals(1, a.getValueAt(0));
      assertEquals(2, a.get(1));
      assertArrayEquals(new double[]{1, 2}, a.get());
    }
    assertThrows(RuntimeException.class, () -> new DoubleArray(0));
    assertThrows(RuntimeException.class, () -> new DoubleArray(new int[0]));
    assertThrows(RuntimeException.class, () -> new DoubleArray(List.of()));
  }

  @Test void appendAfterRead() {
    var trimmed = new DoubleArray();
    trimmed.add(2);
    double[] old = trimmed.get();
    var median = new DoubleArray();
    median.add(2);
    assertEquals(2, median.median());
    for (var a : List.of(trimmed, median, new DoubleArray(new double[]{2}), new DoubleArray(List.of(2.0)))) {
      if (PIN) {
        assertThrows(ArrayIndexOutOfBoundsException.class, () -> a.add(3.0));
        assertEquals(1, a.size());
      } else {
        assertEquals(1, a.add(3.0));
        assertArrayEquals(new double[]{2, 3}, a.get());
        assertEquals(3, a.add(new float[]{4, 5}));
        assertEquals(5, a.add(new double[]{6, 7}));
        assertArrayEquals(new double[]{2, 3, 4, 5, 6, 7}, a.get());
      }
    }
    assertArrayEquals(new double[]{2}, old);
    var empty = new DoubleArray();
    assertEquals(0, empty.get().length);
    if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> empty.add(7));
    else assertEquals(0, empty.add(7));
  }

  @Test void bulkAndScalar() {
    for (int capacity = 1; capacity <= 32; capacity++) {
      var xs = new DoubleArray(capacity);
      assertEquals(-1, xs.add(new double[0]));
      assertEquals(1, xs.add(new double[]{0, 1}));
      assertEquals(3, xs.add(new float[]{2, 3}));
      for (int i = 4; i < 256; i++) assertEquals(i, xs.add(i));
      assertEquals(256, xs.getValueCount());
      for (int i = 0; i < 256; i++) assertEquals(i, xs.getValueAt(i));
      xs.clear();
      assertEquals(0, xs.size());
      assertEquals(0, xs.add(-5));
      assertArrayEquals(new double[]{-5}, xs.get());
    }
  }

  @Test void listContents() {
    var a = new DoubleArray(4);
    a.add(new double[]{12, 6, 4});
    assertEquals(PIN ? List.of(12., 6., 4., 0.) : List.of(12., 6., 4.), a.toList());
    a.clear();
    assertEquals(PIN ? List.of(12., 6., 4., 0.) : List.of(), a.toList());
    a.add(7);
    assertEquals(PIN ? List.of(7., 6., 4., 0.) : List.of(7.), a.toList());
  }

  @Test void listIndependence() {
    var a = new DoubleArray(new double[]{3, -0.0, Double.NaN});
    var copy = a.toList();
    assertEquals(List.of(3., -0.0, Double.NaN), copy);
    copy.set(0, -1.);
    assertEquals(3, a.get(0));
    a.get()[0] = 4.;
    assertEquals(4, a.get(0));
    assertEquals(-1., copy.get(0));
  }

  // Bound any read beyond the original extent before it can grow indefinitely.
  private static class TwoValues extends DoubleArray {
    @Override public double get(int i) {
      if (i >= 2) throw new IllegalStateException("read appended value");
      return super.get(i);
    }
  }

  @Test void appendSelf() {
    var a = new TwoValues();
    a.add(new double[]{5, 7});
    if (PIN) {
      assertThrows(IllegalStateException.class, () -> a.add(a));
    } else {
      assertEquals(3, a.add(a));
    }
    assertArrayEquals(new double[]{5, 7, 5, 7}, a.get());
  }

  @Test void appendOther() {
    var a = new DoubleArray(1);
    var b = new TwoValues();
    assertEquals(-1, a.add(b));
    b.add(new double[]{5, 7});
    assertEquals(1, a.add(b));
    assertEquals(3, a.add(b));
    assertArrayEquals(new double[]{5, 7, 5, 7}, a.get());
    assertArrayEquals(new double[]{5, 7}, b.get());
  }

  @Test void reductions() {
    var a = new DoubleArray();
    assertTrue(Double.isNaN(a.avr()));
    assertTrue(Double.isNaN(a.rootMeanSquareDeviation()));
    assertEquals(0, a.geometricMean());
    assertEquals(0, a.sum());
    assertEquals(Double.MAX_VALUE, a.min());
    assertEquals(-Double.MAX_VALUE, a.max());
    for (int n = 1; n <= 32; n++) {
      // Descending 1..n, followed by offsets to test order and signs.
      for (int offset : new int[]{0, -16, 101}) {
        a.clear();
        for (int j = n; j >= 1; j--) a.add(j + offset);
        int sum = n * (n + 1) / 2;
        int squares = n * (n + 1) * (2 * n + 1) / 6;
        assertEquals(sum + n * offset, a.sum());
        assertEquals((n + 1) / 2.0 + offset, a.avr());
        assertEquals((n + 1) / 2.0 + offset, a.median());
        assertEquals(1 + offset, a.min());
        assertEquals(n + offset, a.max());
        assertEquals(n + offset, a.get(0));
        assertEquals(Math.sqrt((squares + 2 * sum * offset + n * offset * offset) / (double)n),
            a.rootMeanSquareDeviation());
      }
    }
    var b = new DoubleArray(new double[]{1, 8, 64});
    assertEquals(8, b.geometricMean(), 2e-15);
    assertEquals("    1.0    8.0   64.0", b.toString(7, 1));
    assertTrue(b.toString().contains("1.0,8.0,64.0, size=3"));
  }
}
