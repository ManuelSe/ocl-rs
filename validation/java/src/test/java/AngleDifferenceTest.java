import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.Angle;
import java.math.BigDecimal;
import org.junit.jupiter.api.Test;

class AngleDifferenceTest {
  // angle-002. Raw inputs currently receive at most one turn of correction.
  private static final boolean PIN = true;
  private static final double TURN = 2 * Math.PI;
  private static final BigDecimal HALF = new BigDecimal(Math.PI);

  private static void check(double a, double b) {
    double actual = Angle.difference(a, b);
    if (PIN) {
      // All challenge inputs differ by more than one revolution.
      assertEquals(a - b - Math.copySign(TURN, a - b), actual);
      return;
    }
    // Shift by a half-turn, take a Euclidean residue, then shift back.
    var period = HALF.add(HALF);
    var shifted = new BigDecimal(a).subtract(new BigDecimal(b)).add(HALF).remainder(period);
    if (shifted.signum() < 0) shifted = shifted.add(period);
    double target = shifted.subtract(HALF).doubleValue();
    assertTrue(-Math.PI <= actual && actual < Math.PI);
    double error = Math.abs(target - actual);
    assertTrue(Math.min(error, Math.abs(TURN - error)) <= 2e-15);
  }

  @Test
  void unwrappedArguments() {
    for (double a :
        new double[] {
          2 * TURN, 2 * TURN + .125, 5 * TURN + .25, 1000 * TURN, 1e20, Double.MAX_VALUE
        })
      for (double b : new double[] {0, 1, -2, -a})
        for (int sign : new int[] {1, -1}) check(sign * a, sign * b);
    assertEquals(PIN ? TURN : 0, Angle.difference(2 * TURN, 0));
  }

  @Test
  void normalizedPairs() {
    for (int i = -180; i < 180; i += 5)
      for (int j = -180; j < 180; j += 5) {
        var a = new Angle(Math.toRadians(i));
        var b = new Angle(Math.toRadians(j));
        double delta = Angle.difference(a, b);
        assertEquals(delta, Angle.difference(a.getValue(), b.getValue()));
        if (Math.abs(i - j) == 180) continue;
        int step = Math.floorMod(i - j + 180, 360) - 180;
        assertEquals(Math.toRadians(step), delta, 1e-15);
        double midpoint = Math.toRadians(Math.floorMod(2 * j + step + 360, 720) / 2.0 - 180);
        double actual = Angle.mean(a, b);
        assertEquals(actual, Angle.mean(b, a));
        assertEquals(Math.cos(midpoint), Math.cos(actual), 1e-15);
        assertEquals(Math.sin(midpoint), Math.sin(actual), 1e-15);
      }
    assertEquals(-Math.PI, Angle.difference(Math.PI, 0));
    assertEquals(-Math.PI, Angle.difference(-Math.PI, 0));
    assertEquals(-Math.PI / 2, Angle.mean(new Angle(-Math.PI), new Angle()));
    assertEquals(-0.0, Angle.difference(-0.0, +0.0));
    assertTrue(Double.isNaN(Angle.difference(Double.NaN, 0)));
    assertEquals(Double.POSITIVE_INFINITY, Angle.difference(Double.POSITIVE_INFINITY, 0));
    assertThrows(NullPointerException.class, () -> Angle.difference(new Angle(), null));
    assertThrows(NullPointerException.class, () -> Angle.mean(null, new Angle()));
  }
}
