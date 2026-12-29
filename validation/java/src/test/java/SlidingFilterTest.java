import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.filter.SlidingWindow;
import java.util.Arrays;
import org.junit.jupiter.api.Test;

class SlidingFilterTest {
  private static final boolean PIN = true;

  @Test
  void zeroPadding() {
    var kernel = new SlidingWindow(new double[] {.25, .5, .25});
    int[] data = {0, 0, 0, 0, 100, 100, 0, 0, 0, 0, 0};
    assertArrayEquals(new int[] {0, 0, 0, 25, 75, 75, 25, 0, 0, 0, 0}, kernel.filter(data));
    assertArrayEquals(new int[] {0, 0, 0, 0, 100, 100, 0, 0, 0, 0, 0}, data);
    assertArrayEquals(
        new byte[] {50, 25, 0, 25, 50}, kernel.filter(new byte[] {100, 0, 0, 0, 100}));
    assertArrayEquals(new int[] {50}, kernel.filter(new int[] {100}));
    assertArrayEquals(new byte[0], kernel.filter(new byte[0]));
    assertArrayEquals(new int[0], kernel.filter(new int[0]));
    assertArrayEquals(new double[0], kernel.filter(new double[0]));
    for (int n : new int[] {0, 2, 4})
      assertThrows(RuntimeException.class, () -> new SlidingWindow(new double[n]));
  }

  @Test
  void integralConventions() {
    // Historical casts operate per term. Preserve them even where signed results are
    // unconventional.
    var half = new SlidingWindow(new double[] {.5});
    assertArrayEquals(
        new int[] {-1, 0, 0, 0, 1, 1, 2}, half.filter(new int[] {-3, -2, -1, 0, 1, 2, 3}));
    assertArrayEquals(
        new byte[] {-1, 0, 0, 0, 1, 1, 2}, half.filter(new byte[] {-3, -2, -1, 0, 1, 2, 3}));
    var one = new SlidingWindow(new double[] {1});
    assertArrayEquals(
        new int[] {Integer.MIN_VALUE + 1, 0, Integer.MAX_VALUE},
        one.filter(new int[] {Integer.MIN_VALUE, 0, Integer.MAX_VALUE}));
    assertArrayEquals(new byte[] {-127, 0, 127}, one.filter(new byte[] {-128, 0, 127}));
    var blur = new SlidingWindow(new double[] {.25, .5, .25});
    assertArrayEquals(new byte[] {2, 3, 2}, blur.filter(new byte[] {2, 2, 2}));
    assertArrayEquals(new int[] {2, 3, 2}, blur.filter(new int[] {2, 2, 2}));
  }

  @Test
  void floatingSignal() {
    // Direct signal-space expectations before the pin's additive offset.
    compare(new double[] {1}, new double[] {0, -2, 1.5}, 0, -2, 1.5);
    compare(new double[] {.25, .5, .25}, new double[5], 0, 0, 0, 0, 0);
    compare(new double[] {.25, .5, .25}, new double[] {4}, 2);
    compare(new double[] {.25, .5, .25}, new double[] {4, 0, 0, 0, 4}, 2, 1, 0, 1, 2);
    compare(new double[] {.25, .5, .25}, new double[] {0, 0, 8, 0, 0}, 0, 2, 4, 2, 0);
    compare(new double[] {-.5, 0, .5}, new double[] {-2, -1, 0, 1, 2}, -.5, 1, 1, 1, -.5);
    for (int width : new int[] {1, 3, 5, 7}) {
      double[] centered = new double[width];
      centered[width / 2] = 1;
      compare(centered, new double[] {-7, 0, 1, 9}, -7, 0, 1, 9);
      compare(new double[width], new double[] {4, 2, 1}, 0, 0, 0);
    }
  }

  private static void compare(double[] kernel, double[] x, double... expected) {
    double[] before = x.clone();
    var filter = new SlidingWindow(kernel);
    if (PIN) Arrays.setAll(expected, i -> expected[i] + .5 * kernel.length);
    assertArrayEquals(expected, filter.filter(x));
    assertArrayEquals(before, x);
    assertArrayEquals(expected, filter.filter(x));
  }
}
