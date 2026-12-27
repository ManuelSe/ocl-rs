import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.Angle;
import org.junit.jupiter.api.Test;

class AngleOrderingTest {
  // angle-001. A crossing currently makes both directions false.
  private static final boolean PIN = true;

  private static void directions(int a, int b, boolean greater, boolean smaller) {
    var x = new Angle(Math.toRadians(a));
    var y = new Angle(Math.toRadians(b));
    assertEquals(greater, x.isGreaterThan(y));
    assertEquals(smaller, x.isSmallerThan(y));
    assertEquals(greater, y.isSmallerThan(x));
    assertEquals(smaller, y.isGreaterThan(x));
    assertEquals(Math.toRadians(a), x.getValue());
    assertEquals(Math.toRadians(b), y.getValue());
  }

  @Test
  void acrossBoundary() {
    for (int a = -180; a < 180; a += 5)
      for (int b = -180; b < 180; b += 5)
        if (Math.abs(a - b) > 180) {
          int step = Math.floorMod(a - b + 180, 360) - 180;
          directions(a, b, !PIN && step > 0, !PIN && step < 0);
        }
  }

  @Test
  void ordinaryAndTies() {
    for (int a = -180; a < 180; a += 5)
      for (int b = -180; b < 180; b += 5) if (Math.abs(a - b) < 180) directions(a, b, a > b, a < b);
    directions(0, -180, false, false);
    directions(90, -90, false, false);
    var invalid = new Angle(Double.NaN);
    var zero = new Angle();
    assertFalse(invalid.isGreaterThan(zero));
    assertFalse(zero.isSmallerThan(invalid));
    assertThrows(NullPointerException.class, () -> zero.isGreaterThan(null));
    assertThrows(NullPointerException.class, () -> zero.isSmallerThan(null));
  }
}
