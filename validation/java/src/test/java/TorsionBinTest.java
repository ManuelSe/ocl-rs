import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.conf.TorsionDB;
import org.junit.jupiter.api.Test;

class TorsionBinTest {
  private static final boolean PIN = true;
  private static final String FULL = "gJXH@jAJzj@zhYIt[NCEM}@xIB";
  private static final String HALF = "daxH@@RYvjxHaAtdNM|pK[{X";

  // Raw COD rows 5682 and 135 in the original positive orientations.
  private static byte[] source(boolean half) {
    byte[] expected = new byte[72];
    if (half) {
      byte[] part = {
        0, 0, 36, 27, 117, 0, 0, 0, 0, 9, 0, 0, 0, 127, 9, 36, 36, 9, 0, 0, 0, 18, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0
      };
      for (int i = 0; i < 72; i++) expected[i] = part[i % 36];
    } else {
      expected[0] = 127;
      expected[1] = expected[71] = 8;
    }
    return expected;
  }

  @Test
  void stored() {
    TorsionDB.initialize(TorsionDB.MODE_ANGLES);
    TorsionDB.initialize(TorsionDB.MODE_BINS);
    assertArrayEquals(new short[] {0}, TorsionDB.getTorsions(FULL + ">"));
    assertArrayEquals(source(false), TorsionDB.getTorsionBinCounts(FULL + ">"));
    assertArrayEquals(source(true), TorsionDB.getTorsionBinCounts(HALF + "+"));
  }

  @Test
  void reflected() {
    TorsionDB.initialize(TorsionDB.MODE_ANGLES);
    TorsionDB.initialize(TorsionDB.MODE_BINS);
    for (boolean half : new boolean[] {false, true}) {
      String id = half ? HALF + "-" : FULL + "<";
      byte[] data = source(half), expected = new byte[72];
      for (int i = 0; i < 72; i++) {
        int angle = 5 * i;
        expected[Math.floorMod(-angle - (PIN ? 5 : 0), 360) / 5] = data[i];
      }
      assertArrayEquals(expected, TorsionDB.getTorsionBinCounts(id));
      assertArrayEquals(data, TorsionDB.getTorsionBinCounts(TorsionDB.normalizeID(id)));
    }
  }
}
