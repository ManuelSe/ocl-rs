import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.descriptor.flexophore.*;
import com.actelion.research.chem.descriptor.flexophore.generator.ConstantsFlexophoreGenerator;
import java.util.Arrays;
import org.junit.jupiter.api.Test;

class WindowHistogramTest {
  private static final boolean PIN = true;
  private static final double[][] FILTERS = {
    {1}, {.25, .5, .25}, {.125, .25, .25, .25, .125}, {.125, .125, .125, .25, .125, .125, .125}
  };

  static byte[] impulse(int pos) {
    byte[] h = new byte[80];
    h[pos] = 100;
    return h;
  }

  static byte[] expected(int pos, double[] weights) {
    byte[] result = new byte[80];
    int radius = weights.length / 2;
    for (int i = 0; i < weights.length; i++) {
      int target = pos + radius - i;
      if (target >= radius && target < 80 - radius)
        result[target] = (byte) Math.round(100 * weights[i]);
    }
    return result;
  }

  @Test
  void fullWidth() {
    assertArrayEquals(FILTERS[3], ConstantsFlexophoreGenerator.FILTER);
    assertThrows(RuntimeException.class, () -> new SlidingWindowDistHist(new double[] {.5, .5}));
    for (double[] weights : FILTERS) {
      var window = new SlidingWindowDistHist(weights);
      for (int pos = 0; pos < 80; pos++) {
        var d = new DistHist(3);
        d.setDistHist(0, 1, impulse(pos));
        d.setDistHist(0, 2, impulse(79 - pos));
        d.setDistHist(1, 2, impulse(40));
        window.apply(d);
        assertArrayEquals(expected(pos, weights), window.getBlurred(impulse(pos)));
        assertArrayEquals(expected(pos, weights), d.getDistHist(0, 1));
        assertArrayEquals(expected(79 - pos, weights), d.getDistHist(2, 0));
        assertArrayEquals(expected(40, weights), d.getDistHist(1, 2));
      }
    }
  }

  @Test
  void rigidWindow() {
    assertAll(this::pairOffsets, this::filterWidths, this::edges, this::scratchReuse);
  }

  void pairOffsets() {
    var window = new SlidingWindowDistHist(FILTERS[1]);
    var d = new DistHist(3);
    d.setDistHist(0, 2, impulse(25));
    d.setDistHist(1, 2, impulse(47));
    window.apply2RigidOnly(d);
    assertArrayEquals(new byte[80], d.getDistHist(0, 1));
    assertArrayEquals(PIN ? impulse(25) : expected(25, FILTERS[1]), d.getDistHist(0, 2));
    byte[] last = PIN ? impulse(47) : expected(47, FILTERS[1]);
    if (PIN) System.arraycopy(expected(25, FILTERS[1]), 24, last, 24, 3);
    assertArrayEquals(last, d.getDistHist(1, 2));
  }

  void filterWidths() {
    for (double[] weights : FILTERS) {
      var window = new SlidingWindowDistHist(weights);
      var d = new DistHist(2);
      d.setDistHist(0, 1, impulse(40));
      window.apply2RigidOnly(d);
      byte[] actual = d.getDistHist(0, 1);
      if (PIN && weights.length != 3) assertFalse(Arrays.equals(expected(40, weights), actual));
      else assertArrayEquals(expected(40, weights), actual);
    }
  }

  void edges() {
    var d = new DistHist(2);
    d.setDistHist(0, 1, impulse(79));
    var window = new SlidingWindowDistHist(FILTERS[1]);
    if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> window.apply2RigidOnly(d));
    else
      for (double[] weights : FILTERS) {
        var w = new SlidingWindowDistHist(weights);
        for (int pos = 0; pos < 80; pos++)
          for (int i = 0; i < 4; i++)
            for (int j = i + 1; j < 4; j++) {
              var m = new DistHist(4);
              m.setDistHist(i, j, impulse(pos));
              w.apply2RigidOnly(m);
              assertArrayEquals(expected(pos, weights), m.getDistHist(i, j));
              for (int a = 0; a < 4; a++)
                for (int b = a + 1; b < 4; b++)
                  if (a != i || b != j) assertArrayEquals(new byte[80], m.getDistHist(a, b));
            }
      }
  }

  void scratchReuse() {
    var w = new SlidingWindowDistHist(FILTERS[1]);
    var d = new DistHist(2);
    byte[] flexible = new byte[80];
    flexible[0] = 98;
    flexible[1] = 2;
    d.setDistHist(0, 1, flexible);
    w.apply2RigidOnly(d);
    assertArrayEquals(flexible, d.getDistHist(0, 1));
    d.setDistHist(0, 1, impulse(40));
    w.apply(d);
    byte[] result = expected(40, FILTERS[1]);
    if (PIN) result[0] = 98;
    assertArrayEquals(result, d.getDistHist(0, 1));
  }

  @Test
  void cutoff() {
    var w = new SlidingWindowDistHist(FILTERS[1]);
    for (int peak : new int[] {98, 99, 100}) {
      byte[] raw = new byte[80];
      raw[40] = (byte) peak;
      raw[41] = (byte) (100 - peak);
      var d = new DistHist(2);
      d.setDistHist(0, 1, raw);
      w.apply2RigidOnly(d);
      byte[] target = raw.clone();
      if (peak == 99) {
        target[39] = 25;
        target[40] = 50;
        target[41] = 25;
      }
      if (peak == 100) target = expected(40, FILTERS[1]);
      assertArrayEquals(target, d.getDistHist(0, 1));
    }
  }
}
