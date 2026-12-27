import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.forcefield.mmff.Search;
import com.actelion.research.chem.forcefield.mmff.Searchable;
import org.junit.jupiter.api.Test;

class MmffSearchRangeTest {
  // force-018
  private static final boolean PIN = true;

  private static final class Column implements Searchable {
    final int[] values;
    int reads;

    Column(int... values) {
      this.values = values;
    }

    public int length() {
      return values.length;
    }

    public int get(int row, int col) {
      if (++reads > 64) fail("Unbounded row lookup");
      assertEquals(0, col);
      return values[row];
    }
  }

  @Test
  void emptyIntervals() {
    for (boolean low : new boolean[] {true, false}) {
      var c = new Column(3, 3);
      assertEquals(PIN ? 1 : -1, Search.binary(0, 3, 1, 1, low, c));
      if (!PIN) assertEquals(0, c.reads);
      for (int i : new int[] {0, 2}) {
        if (PIN)
          assertThrows(
              ArrayIndexOutOfBoundsException.class, () -> Search.binary(0, 3, i, i, low, c));
        else assertEquals(-1, Search.binary(0, 3, i, i, low, c));
      }
    }
    var table = new Column();
    if (PIN) {
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> Search.binary(0, 7, table));
      assertThrows(
          ArrayIndexOutOfBoundsException.class,
          () -> Search.binary(new int[] {0}, new int[] {7}, table));
    } else {
      assertEquals(-1, Search.binary(0, 7, table));
      assertEquals(-1, Search.binary(new int[] {0}, new int[] {7}, table));
      assertEquals(0, table.reads);
    }
  }

  @Test
  void duplicateBoundaries() {
    int[] v = {Integer.MIN_VALUE, -1, -1, 1, 3, 3, 3, 5, Integer.MAX_VALUE};
    int count = 0;
    for (int lo = 0; lo < v.length; lo++)
      for (int hi = lo + 1; hi <= v.length; hi++)
        for (int key :
            new int[] {Integer.MIN_VALUE, -2, -1, 0, 1, 2, 3, 4, 5, 6, Integer.MAX_VALUE})
          for (boolean low : new boolean[] {true, false}) {
            int expected = -1;
            for (int i = lo; i < hi; i++)
              if (v[i] == key) {
                expected = i;
                if (low) break;
              }
            assertEquals(expected, Search.binary(0, key, lo, hi, low, new Column(v)));
            count++;
          }
    assertEquals(990, count);
    assertEquals(4, Search.binary(0, 3, -5, 30, true, new Column(v)));
    assertEquals(6, Search.binary(0, 3, -5, 30, false, new Column(v)));
    int a = 5, b = 7;
    a = Search.s(b, b = a);
    assertEquals(7, a);
    assertEquals(5, b);
  }

  @Test
  void prefixOrder() {
    // Each successive column is sorted only within equal preceding keys.
    int[][] rows = {
      {4, 0, 8}, {4, 0, 8}, {4, 0, 9}, {7, 0, 1}, {1, 1, 2}, {4, 1, 0}, {4, 1, 3}, {7, 1, 1}
    };
    for (int a = -1; a <= 2; a++)
      for (int b = 0; b <= 8; b++)
        for (int c = -1; c <= 10; c++) {
          int expected = -1;
          for (int i = 0; i < rows.length; i++)
            if (rows[i][1] == a && rows[i][0] == b && rows[i][2] == c) {
              expected = i;
              break;
            }
          var table =
              new Searchable() {
                int reads;

                public int length() {
                  return rows.length;
                }

                public int get(int row, int col) {
                  if (++reads > 100) fail("Unbounded prefix search");
                  return rows[row][col];
                }
              };
          assertEquals(expected, Search.binary(new int[] {1, 0, 2}, new int[] {a, b, c}, table));
        }
  }
}
