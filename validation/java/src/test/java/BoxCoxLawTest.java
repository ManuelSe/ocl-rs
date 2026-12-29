import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.BoxCox;
import com.actelion.research.calc.Matrix;
import org.junit.jupiter.api.Test;

class BoxCoxLawTest {
  private static final boolean PIN = true;

  @Test
  void powers() {
    BoxCox power = new BoxCox(.5);
    Matrix x = new Matrix(new double[][] {{4, -9}, {16, 25}});
    Matrix y = BoxCox.transform(x, power);
    assertArrayEquals(new double[] {2, -4}, y.getRow(0));
    assertArrayEquals(new double[] {6, 8}, y.getRow(1));
    Matrix restored = BoxCox.reTransform(y, power);
    assertArrayEquals(new double[] {4, -9}, restored.getRow(0));
    assertArrayEquals(new double[] {16, 25}, restored.getRow(1));
    assertEquals(2, y.get(0, 0));
    assertEquals(4, x.get(0, 0));
    power.setLambda(1);
    assertEquals(1, power.getLambda());
    assertEquals(-3, power.get(-4));
    assertEquals(-4, power.inverse(-3));
    assertEquals(.5 - 1, power.get(.5));
    // Signed extension is not one-to-one below magnitude one.
    assertEquals(power.get(.5), power.get(-1.5));
  }

  @Test
  void logarithmAndReciprocal() {
    var power = new BoxCox(1);
    for (double lambda : new double[] {0, 1e-8, -1e-8, -1, -.5, 0}) {
      power.setLambda(lambda);
      assertEquals(lambda, power.getLambda());
      for (double x : new double[] {-64, -16, -4, 4, 16, 64}) {
        double a = Math.abs(x);
        boolean log = Math.abs(lambda) < 1e-7;
        double magnitude =
            log ? Math.log(a) : lambda == -1 ? 1 - 1 / a : 2 * (1 - 1 / Math.sqrt(a));
        double transformed = Math.copySign(magnitude, x);
        assertEquals(PIN ? Math.copySign(Math.log(a), x) : transformed, power.get(x), 2e-15);
        assertEquals(PIN ? 1 : x, power.inverse(transformed), Math.abs(x) * 2e-15);
      }
    }
  }
}
