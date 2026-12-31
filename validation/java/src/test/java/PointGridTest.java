import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.PointUtils;
import java.awt.Point;
import java.util.*;
import org.junit.jupiter.api.Test;

class PointGridTest {
  private static final boolean PIN = true;

  private static void check(int x, int y, int dx, int dy, boolean empty) {
    Point a = new Point(x - dx, y - dy), b = new Point(x, y);
    var expected = new ArrayList<Point>();
    if (!empty)
      for (int i = 0; i <= dx; i++)
        for (int j = 0; j <= dy; j++) expected.add(new Point(x - dx + i, y - dy + j));
    assertEquals(expected, PointUtils.getPointsBetween(a, b));
    assertEquals(expected, PointUtils.getPointsBetween(b, a));
    assertEquals(new Point(x, y), b);
    assertEquals(new Point(x - dx, y - dy), a);
  }

  @Test
  void upperLimit() {
    int m = Integer.MAX_VALUE;
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < 4; j++) {
        check(m, 7, i, j, PIN);
        check(-3, m, i, j, PIN);
        check(m, m, i, j, PIN);
      }
  }

  @Test
  void controls() {
    for (int x : new int[] {Integer.MIN_VALUE + 3, -7, 0, Integer.MAX_VALUE - 1})
      for (int y : new int[] {Integer.MIN_VALUE + 3, -7, 0, Integer.MAX_VALUE - 1})
        for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) check(x, y, i, j, false);
  }
}
