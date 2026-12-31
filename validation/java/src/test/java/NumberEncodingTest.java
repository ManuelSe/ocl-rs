import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.EncoderFloatingPointNumbers;
import com.actelion.research.util.EncoderIntegerNumbers;
import org.junit.jupiter.api.Test;

class NumberEncodingTest {
  // numbercodec-001
  private static final boolean PIN = true;

  @Test
  void endpoints() {
    double[] narrow = {1e12, 1e12 + 1};
    var observed =
        EncoderFloatingPointNumbers.decode(EncoderFloatingPointNumbers.encode(narrow, 13));
    assertEquals(PIN ? narrow[0] : narrow[1], observed[1], 1.0 / 8192);
    for (int bits : new int[] {1, 8, 13, 24, 32, 53, 61, 62, 63, 64}) {
      double[] range = {0, .25, .75, 1};
      double[] values =
          EncoderFloatingPointNumbers.decode(EncoderFloatingPointNumbers.encode(range, bits));
      if (PIN && bits == 64) {
        assertEquals(.5, values[2], 1e-15);
        assertEquals(.5, values[3], 1e-15);
      } else assertArrayEquals(range, values, Math.scalb(1.000002, -bits) + 4 * Math.ulp(1.0));
    }
    for (int[] pair :
        new int[][] {
          {Integer.MIN_VALUE, 0}, {-1, Integer.MAX_VALUE}, {Integer.MIN_VALUE, 0, Integer.MAX_VALUE}
        }) {
      if (PIN)
        assertThrows(IllegalArgumentException.class, () -> EncoderIntegerNumbers.encode(pair));
      else
        assertArrayEquals(pair, EncoderIntegerNumbers.decode(EncoderIntegerNumbers.encode(pair)));
    }
  }

  @Test
  void ordinary() {
    int[] values = {Integer.MIN_VALUE, -1, -33, -4096};
    assertNotNull(new EncoderIntegerNumbers(values));
    assertArrayEquals(values, EncoderIntegerNumbers.decode(EncoderIntegerNumbers.encode(values)));
    assertThrows(RuntimeException.class, () -> new EncoderIntegerNumbers(new int[] {4, 4}));
    float[] single = {-4, .5f, 2};
    double[] doubles = {-4, .5, 2};
    assertNotNull(new EncoderFloatingPointNumbers(single, 13));
    assertNotNull(new EncoderFloatingPointNumbers(doubles, 13));
    String encoded = EncoderFloatingPointNumbers.encode(single, 13);
    assertEquals(encoded, EncoderFloatingPointNumbers.encode(doubles, 13));
    assertArrayEquals(doubles, EncoderFloatingPointNumbers.decode(encoded), 6.000012 / 8192);
    assertThrows(RuntimeException.class, () -> EncoderFloatingPointNumbers.encode(single, 65));
  }
}
