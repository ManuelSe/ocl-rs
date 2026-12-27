import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.Angle;
import org.junit.jupiter.api.Test;

class AngleNormalizationTest {
  // angle-003. Pin accumulates error with repeated whole-turn subtraction.
  private static final boolean PIN = true;
  private static final double TURN = 2 * Math.PI;

  @Test
  void manyTurns() {
    // At these values the pin's loop step makes no progress. Never call it here.
    for (double x : new double[] {0x1.0p60, Double.MAX_VALUE, Double.POSITIVE_INFINITY}) {
      assertEquals(x, x - TURN);
      assertEquals(-x, -x + TURN);
    }
    // Small, terminating witnesses. Residues are exact binary64 observations.
    double[] residue = {-0x1.4p-45, -0x1.5p-43, 0x1.38p-42, 0x1.cep-40};
    for (int i = 0; i < 4; i++)
      for (int sign : new int[] {-1, 1}) {
        double x = sign * (16 << i) * TURN;
        double expected = PIN ? sign * residue[i] : 0;
        assertEquals(expected, new Angle(x).getValue());
        var a = new Angle();
        a.setValue(x);
        assertEquals(expected, a.getValue());
        a.setValue(0);
        a.add(x);
        assertEquals(expected, a.getValue());
        a.setValue(0);
        a.subtract(-x);
        assertEquals(expected, a.getValue());
      }
  }

  @Test
  void ordinaryOperations() {
    var zero = new Angle();
    assertEquals(0.0, zero.getValue());
    assertEquals(TURN, zero.TWO_PI);
    assertEquals(-Math.PI, new Angle(Math.PI).getValue());
    assertEquals(-Math.PI, new Angle(-Math.PI).getValue());
    assertEquals(-0.0, new Angle(-0.0).getValue());
    assertEquals("90.0 degrees", new Angle(Math.PI / 2).toString());
    for (int degrees = -360; degrees <= 360; degrees += 15) {
      int canonical = Math.floorMod(degrees + 180, 360) - 180;
      var a = new Angle(Math.toRadians(degrees));
      assertEquals(Math.toRadians(canonical), a.getValue(), 7e-16);
      assertEquals(canonical, a.toDegrees(), 5e-14);
      var copy = new Angle(a);
      a.normalize();
      assertEquals(a.getValue(), copy.getValue());
      copy.add(new Angle(Math.PI / 2));
      copy.subtract(new Angle(Math.PI / 2));
      assertEquals(a.getValue(), copy.getValue(), 1e-15);
      assertEquals(Math.toRadians(canonical), a.getValue(), 7e-16);
    }
    var a = new Angle(2);
    a.add(a);
    assertEquals(4 - TURN, a.getValue());
    a.subtract(a);
    assertEquals(0, a.getValue());
    assertThrows(NullPointerException.class, () -> new Angle(null));
    assertThrows(NullPointerException.class, () -> a.add(null));
    assertThrows(NullPointerException.class, () -> a.subtract(null));
  }

  @Test
  void trigonometry() {
    double[] sin = {
      0,
      .5,
      Math.sqrt(3) / 2,
      1,
      Math.sqrt(3) / 2,
      .5,
      0,
      -.5,
      -Math.sqrt(3) / 2,
      -1,
      -Math.sqrt(3) / 2,
      -.5
    };
    for (int i = 0; i < 12; i++) {
      double y = sin[i], x = sin[(i + 3) % 12];
      var a = new Angle(Math.toRadians(30 * i));
      assertEquals(y, a.sin(), 1e-15);
      assertEquals(x, a.cos(), 1e-15);
      if (x != 0) assertEquals(y / x, a.tan(), 4e-15);
      assertEquals(a.getValue(), Angle.arctan(y, x).getValue(), 1e-15);
      assertEquals(
          Math.toRadians(i == 6 ? -180 : 30 * Math.min(i, 12 - i)),
          Angle.arccos(x).getValue(),
          1e-15);
      int asin = i <= 3 ? i : i <= 9 ? 6 - i : i - 12;
      assertEquals(Math.toRadians(30 * asin), Angle.arcsin(y).getValue(), 1e-15);
    }
    assertEquals(-Math.PI, Angle.arctan(+0.0, -1).getValue());
    assertEquals(-Math.PI, Angle.arctan(-0.0, -1).getValue());
    assertEquals(-0.0, Angle.arctan(-0.0, +0.0).getValue());
    assertTrue(Double.isNaN(Angle.arccos(2).getValue()));
    assertTrue(Double.isNaN(Angle.arcsin(-2).getValue()));
    assertTrue(Double.isNaN(new Angle(Double.NaN).cos()));
  }
}
