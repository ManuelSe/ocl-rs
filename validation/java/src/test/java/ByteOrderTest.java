import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.ByteArrayArrayComparator;
import java.util.*;
import org.junit.jupiter.api.Test;

class ByteOrderTest {
  private static final boolean PIN = true;
  private final ByteArrayArrayComparator comparator = new ByteArrayArrayComparator();

  @Test
  void prefix() {
    byte[][] shortKey = {{1}};
    byte[][] longKey = {{1}, {2}};
    assertEquals(-1, comparator.compare(shortKey, longKey));
    assertEquals(PIN ? -1 : 1, comparator.compare(longKey, shortKey));
    List<byte[][]> values = new ArrayList<>();
    byte[][] rows = {null, {}, {-128}, {-1}, {0}, {0, 1}, {127}};
    values.add(null);
    values.add(new byte[0][]);
    for (byte[] x : rows) {
      values.add(new byte[][] {x});
      for (byte[] y : rows) values.add(new byte[][] {x, y});
    }
    Comparator<byte[]> rowOrder = Comparator.nullsLast(Arrays::compare);
    Comparator<byte[][]> order = Comparator.nullsLast((a, b) -> Arrays.compare(a, b, rowOrder));
    int differences = 0;
    for (byte[][] a : values)
      for (byte[][] b : values) {
        int expected = Integer.signum(order.compare(a, b));
        int actual = comparator.compare(a, b);
        if (actual != expected) {
          assertTrue(PIN);
          assertEquals(1, expected);
          assertEquals(-1, actual);
          assertNotNull(a);
          assertNotNull(b);
          assertTrue(a.length > b.length && Arrays.deepEquals(Arrays.copyOf(a, b.length), b));
          differences++;
        }
      }
    assertEquals(PIN ? 105 : 0, differences);
  }

  @Test
  void controls() {
    byte[][] row = {{-1, 2}, null};
    assertEquals(0, comparator.compare(row, new byte[][] {{-1, 2}, null}));
    assertEquals(1, comparator.compare(null, row));
    assertEquals(-1, comparator.compare(row, new byte[][] {{1}}));
    assertEquals(1, comparator.compare(row, new byte[][] {{-1}}));
  }
}
