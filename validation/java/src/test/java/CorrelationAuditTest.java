import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.CorrelationCalculator;
import com.actelion.research.calc.INumericalDataColumn;
import com.actelion.research.util.datamodel.DoubleArray;
import org.junit.jupiter.api.Test;

class CorrelationAuditTest {
  private static final int PEARSON = CorrelationCalculator.TYPE_BRAVAIS_PEARSON;
  private static final int SPEARMAN = CorrelationCalculator.TYPE_SPEARMAN;
  private static final boolean PIN = true;

  private record Column(double... values) implements INumericalDataColumn {
    @Override public int getValueCount() { return values.length; }
    @Override public double getValueAt(int i) { return values[i]; }
  }

  private static double[] ranks(double[] values, int n) {
    var ranks = new double[n];
    for (int i = 0; i < n; i++) {
      // Twice the one-based average rank, counting ties without sorting.
      ranks[i] = 1;
      for (int j = 0; j < n; j++)
        ranks[i] += values[j] < values[i] ? 2 : values[j] == values[i] ? 1 : 0;
    }
    return ranks;
  }

  private static double expected(double[] x, double[] y, int n, int type) {
    if (type == SPEARMAN) {
      x = ranks(x, n);
      y = ranks(y, n);
    }
    // Pairwise differences avoid sample means. Both numerator and denominator
    // have the same factor n compared with centered sums.
    double a = 0, b = 0, c = 0;
    for (int i = 1; i < n; i++) {
      for (int j = 0; j < i; j++) {
        double dx = x[i] - x[j], dy = y[i] - y[j];
        a += dx * dx;
        b += dy * dy;
        c += dx * dy;
      }
    }
    return a == 0 || b == 0 ? Double.NaN : c / Math.sqrt(a * b);
  }

  @Test void allFourRowPairs() {
    var calc = new CorrelationCalculator();
    double[] alphabet = {-2, 0, 3, Double.NaN};
    for (int index = 0; index < 65536; index++) {
      double[] x = new double[4], y = new double[4], a = new double[4], b = new double[4];
      int n = 0;
      for (int i = 0; i < 4; i++) {
        x[i] = alphabet[(index >> (4 * i)) & 3];
        y[i] = alphabet[(index >> (4 * i + 2)) & 3];
        if (Double.isFinite(x[i]) && Double.isFinite(y[i])) {
          a[n] = x[i];
          b[n++] = y[i];
        }
      }
      for (int type = 0; type <= 1; type++) {
        double r = calc.calculateCorrelation(new Column(x), new Column(y), type);
        assertEquals(n, calc.getValueCount());
        assertEquals(expected(a, b, n, type), r, 2e-15);
      }
    }
  }

  @Test void rankTransforms() {
    var calc = new CorrelationCalculator();
    var a = new DoubleArray(new double[]{0, -0., 1, 2, 3});
    var b = new DoubleArray(new double[]{0, 0, 1, 4, 9});
    var c = new DoubleArray(new double[]{7, 7, 6, 3, -2});
    double linear = calc.calculateCorrelation(a, b, PEARSON);
    assertTrue(linear > 0 && linear < 1);
    assertEquals(-linear, calc.calculateCorrelation(a, c, PEARSON), 2e-15);
    assertEquals(1, calc.calculateCorrelation(a, b, SPEARMAN));
    assertEquals(-1, calc.calculateCorrelation(c, a, SPEARMAN));
    assertEquals(5, calc.getValueCount());
  }

  @Test void pairCounts() {
    var calc = new CorrelationCalculator();
    var x = new Column(1, 2, 3, 4);
    var y = new Column(3, 2, 1, Double.NaN);
    var z = new Column(3, 3, Double.NaN, 3);
    assertNull(calc.getValueCountMatrix());
    for (int type : new int[]{PEARSON, SPEARMAN}) {
      var rs = calc.calculateMatrix(new INumericalDataColumn[]{x, y, z}, type);
      var counts = calc.getValueCountMatrix();
      assertEquals(3, rs.length);
      assertNull(rs[0]);
      assertNull(counts[0]);
      assertArrayEquals(new int[]{3}, counts[1]);
      assertArrayEquals(new int[]{3, 2}, counts[2]);
      assertArrayEquals(new double[]{-1}, rs[1]);
      assertArrayEquals(new double[]{Double.NaN, Double.NaN}, rs[2]);
      assertEquals(0, calc.calculateMatrix(new INumericalDataColumn[0], type).length);
      assertEquals(0, calc.getValueCountMatrix().length);
      assertArrayEquals(new int[]{3, 2}, counts[2]);
    }
  }

  @Test void countReuse() {
    var calc = new CorrelationCalculator();
    var a = new Column(1, 2, 3);
    var b = new Column(1, 2);
    for (int type : new int[]{PEARSON, SPEARMAN}) {
      var rs = calc.calculateMatrix(new INumericalDataColumn[]{a, a, b}, type);
      assertEquals(1, rs[1][0]);
      assertTrue(Double.isNaN(rs[2][0]));
      assertArrayEquals(PIN ? new int[]{3, 3} : new int[]{0, 0}, calc.getValueCountMatrix()[2]);
      assertTrue(Double.isNaN(calc.calculateCorrelation(a, b, type)));
      assertEquals(PIN ? 3 : 0, calc.getValueCount());
      assertTrue(Double.isNaN(calc.calculateCorrelation(a, b, type)));
      assertEquals(1, calc.calculateCorrelation(b, b, type));
      assertEquals(2, calc.getValueCount());
    }
    for (var singleton : new Column[]{new Column(4), new Column(Double.NaN), new Column()}) {
      calc.calculateCorrelation(a, a, SPEARMAN);
      assertTrue(Double.isNaN(calc.calculateCorrelation(singleton, singleton, SPEARMAN)));
      int n = singleton.getValueCount() == 1 && Double.isFinite(singleton.getValueAt(0)) ? 1 : 0;
      assertEquals(PIN ? 3 : n, calc.getValueCount());
    }
    assertTrue(Double.isNaN(calc.calculateCorrelation(a, a, CorrelationCalculator.TYPE_NONE)));
    assertEquals(PIN ? 3 : 0, calc.getValueCount());
  }
}
