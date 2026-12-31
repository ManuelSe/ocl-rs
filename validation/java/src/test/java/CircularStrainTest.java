import static com.actelion.research.chem.conf.TorsionDB.*;
import static org.junit.jupiter.api.Assertions.*;

import org.junit.jupiter.api.Test;

class CircularStrainTest {
  private static final boolean PIN = true;
  private static final String ID = "gFp@LdaahUTrGVrVmsMkiC__dmc`>";

  @Test
  void left() {
    initialize(MODE_ANGLES);
    assertArrayEquals(new short[] {-4, 12}, getTorsionRanges(ID)[0]);
    for (int d = -180; d < 0; d++) {
      int expected = d < -9 ? TORSION_RED : d < -4 ? TORSION_YELLOW : TORSION_GREEN;
      assertEquals(PIN ? TORSION_RED : expected, getTorsionStrainClass(ID, Math.toRadians(d)));
    }
  }

  @Test
  void right() {
    initialize(MODE_ANGLES);
    assertArrayEquals(new short[] {12, 41}, getTorsionRanges(ID)[1]);
    for (int d = 0; d <= 180; d++) {
      int expected = d <= 41 ? TORSION_GREEN : d <= 46 ? TORSION_YELLOW : TORSION_RED;
      assertEquals(expected, getTorsionStrainClass(ID, Math.toRadians(d)));
    }
  }
}
