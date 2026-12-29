import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.datamodel.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ModelPairTest {
  @Test
  void append() {
    var a = new ModelXY(2, 2, 1);
    a.X.setRow(0, new double[] {-1.8, 2.9});
    a.X.setRow(1, new double[] {3, 4});
    a.Y.set(0, 0, 81);
    a.Y.set(1, 0, 82);
    var b = new ModelXY(List.of(new XY(new double[] {5, 6}, new double[] {83})));
    var all = ModelXY.appendRows(a, b);
    assertEquals(3, all.size());
    assertEquals(2, all.X.cols());
    assertEquals(1, all.Y.cols());
    assertArrayEquals(new int[] {-1, 2}, all.toIntegerListX().get(0));
    a.X.set(1, 1, 0);
    b.Y.set(0, 0, 0);
    assertEquals(4, all.X.get(1, 1));
    assertEquals(83, all.Y.get(2, 0));
    all.X.set(2, 1, 9);
    all.Y.set(0, 0, 2);
    assertEquals(6, b.X.get(0, 1));
    assertEquals(81, a.Y.get(0, 0));
  }

  @Test
  void copies() {
    var a =
        new ModelXY(
            List.of(
                new XY(new double[] {2}, new double[] {6, 10}),
                new XY(new double[] {1}, new double[] {9, 5})));
    var rows = a.getAsList();
    var indexed = new ModelXYIndex(a.X, a.Y).getAsListWithIndex();
    assertTrue(XY.getComparatorY(1).compare(rows.get(0), rows.get(1)) > 0);
    var sorted = a.getSortedByY(1);
    assertEquals(1, sorted.X.get(0, 0));
    assertArrayEquals(new double[] {9, 5}, sorted.Y.getRow(0));
    var into = new ModelXY();
    into.deepCopy(a);
    var clones = List.of(into, new ModelXY(a), a.getDeepClone());
    a.X.set(0, 0, 0);
    a.Y.set(1, 0, 0);
    for (var c : clones) {
      assertEquals(2, c.X.get(0, 0));
      assertEquals(9, c.Y.get(1, 0));
    }
    assertEquals(2, new ModelXY(rows).X.get(0, 0));
    assertEquals(9, new ModelXY(new ArrayList<XY>(indexed)).Y.get(1, 0));
  }

  @Test
  void indexedRecords() {
    double[] x = {1, 2};
    var a = new XYIndex(x, new double[] {2}, 140);
    var b = new XYIndex(new double[] {3, 4}, new double[] {1});
    var sorted = new ArrayList<XY>(List.of(a, b));
    sorted.sort(XY.getComparatorY(0));
    var m = new ModelXY(sorted);
    x[0] = -100;
    assertArrayEquals(new double[] {3, 4}, m.X.getRow(0));
    assertArrayEquals(new double[] {1, 2}, m.X.getRow(1));
  }
}
