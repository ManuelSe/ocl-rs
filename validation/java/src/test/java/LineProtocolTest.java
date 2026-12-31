import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.optimization.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class LineProtocolTest {
  static final class Path implements Evaluable {
    final double target, k;
    double position;
    final List<Double> steps = new ArrayList<>();

    Path(double target, double k) {
      this.target = target;
      this.k = k;
    }

    public void setState(double[] a) {
      position = a[0];
      steps.add(position);
    }

    public double[] getState() {
      return new double[] {position};
    }

    public double getFGValue(double[] g) {
      double d = position - target;
      g[0] = k == 0 ? -1 : k * d;
      return k == 0 ? -position : .5 * k * d * d;
    }

    void search(double scale, double move, boolean success) {
      double[] g = {0}, d = {scale};
      Object[] result = LineAccess.search(this, getFGValue(g), g, d, move);
      assertSame(g, result[1]);
      assertEquals(success, result[2]);
      double[] check = {0};
      assertEquals(getFGValue(check), result[0]);
      assertArrayEquals(check, g);
      assertEquals(1, Math.abs(d[0]));
    }
  }

  @Test
  void bounds() {
    for (double sign : new double[] {-1, 1}) {
      Path shortStep = new Path(sign * 1e-6, 1);
      shortStep.search(sign * 2, 0, true);
      assertEquals(List.of(sign * 1e-6), shortStep.steps);
      Path longStep = new Path(sign * .1, 1);
      longStep.search(sign * 2, 1, true);
      assertEquals(List.of(sign * .1), longStep.steps);
      Path shortVector = new Path(sign / 64, 1);
      shortVector.search(sign / 64, 1, true);
      assertEquals(List.of(sign / 64), shortVector.steps);
    }
  }

  @Test
  void twoOvershoots() {
    for (double k : new double[] {64, 256})
      for (double sign : new double[] {-1, 1})
        for (int i = 1; i <= 11; i++) {
          double dx = sign * i / 2048;
          Path f = new Path(dx, k);
          f.search(k * dx, .25 * k * Math.abs(dx), i == 11);
          double first = sign * Math.min(.1, k * Math.abs(dx));
          assertEquals(first, f.steps.get(0));
          assertEquals(first / 10, f.steps.get(1));
          assertEquals(i == 11 ? first / 10 : 0, f.position);
          assertEquals(i == 11 ? 2 : 3, f.steps.size());
        }
  }

  @Test
  void constantSlope() {
    Path f = new Path(0, 0);
    f.search(2, .25, false);
    assertEquals(41, f.steps.size());
    // 20 capped steps followed by .01, .02, .04, .08 and 16 capped steps.
    assertEquals(3.75, f.position, 40 * Math.ulp(4.));
    assertEquals(f.steps.get(39), f.steps.get(40));
    for (int i = 1; i < 40; i++) assertTrue(f.steps.get(i) > f.steps.get(i - 1));
  }
}
