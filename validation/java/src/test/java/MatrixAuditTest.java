import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import org.junit.jupiter.api.Test;

class MatrixAuditTest {
  private static Matrix sample() {
    return new Matrix(new double[][] {{-8, -6}, {-2, -9}, {-4, -3}});
  }

  @Test
  void maximumControl() {
    Matrix m = sample();
    assertEquals(-2, m.getMax());
    assertEquals(-2, m.getMax(0));
    assertEquals(-3, m.getMax(1));
    Matrix positive = new Matrix(new double[][] {{8, 6}, {2, 9}, {4, 3}});
    assertEquals(9, positive.getMaximumValue());
    assertEquals(positive.getMax(), positive.getMaximumValue());
  }

  @Test
  void nonpositiveMaximum() {
    // matrix-001. The observed sentinel is never a member of either input.
    for (Matrix m : new Matrix[] {sample(), new Matrix(new double[][] {{-1, 0}})}) {
      double actual = m.getMaximumValue();
      assertEquals(Double.MIN_VALUE, actual);
      assertEquals(0, m.getNumElementsEqual(actual));
      assertNotEquals(m.getMax(), actual);
    }
  }

  @Test
  void selectionControl() {
    Matrix m = sample();
    assertEquals(-14.0 / 3, m.getMeanCol(0));
    assertEquals(-6, m.getMeanCol(1));
    assertTrue(m.getMeanCols().equal(m.getMeanCols(new int[] {2, 0, 1})));
    Matrix subset = new Matrix(new double[][] {{-8, -6}, {-4, -3}});
    assertEquals(-6, subset.getMeanCol(0));
    assertEquals(-4.5, subset.getMeanCol(1));
  }

  @Test
  void selectedRowDivisor() {
    // matrix-002. Two selected rows, three rows in the backing matrix.
    for (int[] rows : new int[][] {{0, 2}, {2, 0}}) {
      Matrix m = sample();
      assertEquals(-4, m.getMeanCol(0, rows));
      Matrix means = m.getMeanCols(rows);
      assertEquals(-4, means.get(0, 0));
      assertEquals(-3, means.get(0, 1));
      assertNotEquals(-6, means.get(0, 0));
      assertNotEquals(-4.5, means.get(0, 1));
    }
    Matrix constant = new Matrix(new double[][] {{9}, {9}, {9}});
    assertEquals(3, constant.getMeanCol(0, new int[] {1}));
    assertEquals(9, constant.getMeanCol(0));
  }
}
