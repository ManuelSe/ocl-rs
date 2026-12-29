import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.ScaleClasses;
import com.actelion.research.calc.regression.linear.pls.SimPLS;
import java.text.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class MatrixScaleTest {
  @Test
  void intervals() {
    var descending = new ScaleClasses.Limit(-2, 0, 9, 1);
    assertTrue(descending.isInRange(-2));
    assertTrue(descending.isInRange(0));
    assertFalse(descending.isInRange(Math.nextDown(-2.)));
    assertFalse(descending.isInRange(Math.nextUp(0.)));
    assertEquals(5, descending.scale(-1));
    var map = new ScaleClasses();
    map.add(1, 3, 3, -1);
    map.add(descending);
    map.add(0, 1, 1, 3);
    assertTrue(map.validate());
    for (int i = -8; i <= 12; i++) {
      double x = i / 4.;
      double expected = x < 0 ? 1 - 4 * x : x <= 1 ? 1 + 2 * x : 5 - 2 * x;
      assertEquals(expected, map.scale(x));
      assertEquals((float) expected, map.scale((float) x));
    }
    // These are outside the mapped intervals. The overloads use different sentinels.
    assertTrue(Double.isNaN(map.scale(4.)));
    assertEquals(0, map.scale(4f));
    map.add(4, 5, 0, 1);
    assertFalse(map.validate());
    assertThrows(RuntimeException.class, () -> map.scale(1.));
    map.add(3, 4, -1, 0);
    assertTrue(map.validate());
    assertEquals(-.5, map.scale(3.5));
    for (double gap : new double[] {-2e-7, -5e-8, 5e-8, 2e-7}) {
      var tolerance = new ScaleClasses();
      tolerance.add(-1, 0, 0, 1);
      tolerance.add(gap, 1, 1, 2);
      assertEquals(Math.abs(gap) <= 1e-7, tolerance.validate());
    }
  }

  @Test
  void storage() {
    double[][] x = {{-1, 2}, {3, 4}, {5, -6}};
    Matrix m = new Matrix(1, 1);
    m.set(x);
    assertEquals(3, m.rows());
    assertEquals(2, m.cols());
    m.increase(2, 1, 7.5);
    assertEquals(-6, x[2][1]);
    assertEquals(1.5, m.get(2, 1));
    x[0][1] = 0;
    assertEquals(2, m.get(0, 1));
    m.setFlat(x);
    assertSame(x, m.getArray());
    m.increase(0, 1, -3);
    assertEquals(-3, x[0][1]);
    x[2][0] = 100;
    assertEquals(100, m.get(2, 0));
    var nf = new DecimalFormat("0.00", DecimalFormatSymbols.getInstance(Locale.ROOT));
    assertEquals("   -3.00", Matrix.format(m.get(0, 1), nf, 8));
    assertEquals("100.00", Matrix.format(m.get(2, 0), nf, 3));
  }

  @Test
  void products() {
    // The inner product lengths exercise each remainder after four-term blocks.
    for (int n = 1; n <= 12; n++) {
      double[][] left = new double[2][n], right = new double[n][3], product = new double[2][3];
      for (int k = 0; k < n; k++) {
        for (int i = 0; i < 2; i++) left[i][k] = 2 * i - k;
        for (int j = 0; j < 3; j++) right[k][j] = 3 * k - j;
        for (int i = 0; i < 2; i++)
          for (int j = 0; j < 3; j++) product[i][j] += left[i][k] * right[k][j];
      }
      for (boolean ta : new boolean[] {false, true})
        for (boolean tb : new boolean[] {false, true}) {
          Matrix a = ta ? new Matrix(left).getTranspose() : new Matrix(left);
          Matrix b = tb ? new Matrix(right).getTranspose() : new Matrix(right);
          var beforeA = a.getArrayCopy();
          var beforeB = b.getArrayCopy();
          assertArrayEquals(product, a.multiply(ta, tb, b).getArray());
          assertArrayEquals(beforeA, a.getArray());
          assertArrayEquals(beforeB, b.getArray());
          Matrix incompatible = tb ? new Matrix(3, n + 1) : new Matrix(n + 1, 3);
          assertThrows(RuntimeException.class, () -> a.multiply(ta, tb, incompatible));
        }
    }
  }

  @Test
  void centering() {
    var b = new Matrix(new double[][] {{2, -1}, {.5, 3}});
    var x = new Matrix(new double[][] {{1, 2}, {3, 4}});
    var y = new Matrix(new double[][] {{2.5, 5}, {7.5, 9}});
    var sample = new Matrix(new double[][] {{4, 1}, {1, 7}, {2, 3}});
    var centered = new Matrix(new double[][] {{2, -2}, {-1, 4}, {0, 0}});
    var before = sample.getArrayCopy();
    assertArrayEquals(
        new double[][] {{3, -8}, {0, 13}, {0, 0}}, SimPLS.invLinReg_Yhat(b, centered).getArray());
    assertArrayEquals(
        new double[][] {{8, -1}, {5, 20}, {5, 7}},
        SimPLS.invLinReg_Yhat(b, x, sample, y).getArray());
    assertArrayEquals(before, sample.getArray());
  }
}
