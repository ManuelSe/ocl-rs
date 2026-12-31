import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.DoubleFormat;
import org.junit.jupiter.api.Test;

class DoubleInfinityTest {
  private static final boolean PIN = true;

  @Test
  void negative() {
    String expected = PIN ? "Infinity" : "-Infinity";
    double value = Double.NEGATIVE_INFINITY;
    assertEquals(expected, DoubleFormat.toString(value));
    for (int n = 1; n <= 14; n++) {
      assertEquals(expected, DoubleFormat.toString(value, n));
      assertEquals(expected, DoubleFormat.toString(value, n, false));
      assertEquals(
          expected, DoubleFormat.toString(value, DoubleFormat.ROUNDING_MODE_SIGNIFICANT_DIGITS, n));
    }
  }

  @Test
  void controls() {
    assertEquals(
        "-Infinity",
        DoubleFormat.toString(Double.NEGATIVE_INFINITY, DoubleFormat.ROUNDING_MODE_NONE, 0));
    assertEquals("Infinity", DoubleFormat.toString(Double.POSITIVE_INFINITY));
    assertEquals("NaN", DoubleFormat.toString(Double.NaN));
    assertEquals("0.6", DoubleFormat.toString(0.62, DoubleFormat.ROUNDING_MODE_MULTIPLE_OF, 0.1));
    assertEquals("-12.25", DoubleFormat.toString(-12.25, 4));
    assertEquals("0.00", DoubleFormat.toString(0, 3, false));
  }
}
