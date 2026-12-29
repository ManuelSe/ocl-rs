import static org.junit.jupiter.api.Assertions.*;

import org.junit.jupiter.api.Test;
import smile.math.Math;

class MatrixLocationTest {
  private static final boolean PIN = true;

  private static double[][] shifted(double a) {
    return new double[][] {{a, a + 1}, {a + 1, a + 1}, {a + 1, a}};
  }

  @Test
  void translatedColumns() {
    var data = shifted(0x1p52);
    var saved = shifted(0x1p52);
    var cov = Math.cov(data);
    var cor = Math.cor(data);
    for (int i = 0; i < 2; i++) {
      assertArrayEquals(saved[i], data[i]);
      assertEquals(PIN ? 1. : 1. / 3, cov[i][i], 1e-15);
      assertEquals(PIN ? .5 : -1. / 6, cov[i][1 - i], 1e-15);
      assertEquals(PIN ? .5 : -.5, cor[i][1 - i], 1e-15);
      assertEquals(1., cor[i][i], 1e-15);
    }
  }

  @Test
  void suppliedCenter() {
    for (double a : new double[] {0., 0x1p52}) {
      var data = shifted(a);
      double[] center = {a, a};
      assertArrayEquals(new double[] {1., .5}, Math.cov(data, center)[0]);
      assertArrayEquals(new double[] {.5, 1.}, Math.cor(data, center)[1]);
      assertArrayEquals(new double[] {a, a}, center);
    }
    assertEquals(-.5, Math.cor(shifted(0.))[1][0], 1e-15);
    assertTrue(Double.isNaN(Math.cor(new double[][] {{2.}, {2.}, {2.}})[0][0]));
  }
}
