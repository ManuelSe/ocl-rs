import com.actelion.research.util.ScaleLabel;
import com.actelion.research.util.ScaleLabelCreator;
import java.util.List;

/** Record only. Keep unbounded parent cases out of the ordinary suite. */
public class ScaleGrid {
  private static void record(String panel, boolean logarithmic, double low, double high) {
    List<ScaleLabel> ticks =
        logarithmic
            ? ScaleLabelCreator.createLogarithmicLabelList(low, high)
            : ScaleLabelCreator.createLinearLabelList(low, high);
    StringBuilder line = new StringBuilder(panel).append(' ').append(low).append(' ').append(high);
    for (ScaleLabel tick : ticks)
      line.append(' ')
          .append(tick.label)
          .append(',')
          .append(tick.value)
          .append(',')
          .append(tick.position);
    System.out.println(line);
  }

  public static void main(String[] args) {
    for (int i = -24; i <= 24; i++) {
      for (int width = 5; width <= 49; width++) record("linear", false, i * 37, i * 37 + width);
      for (double length :
          new double[] {0.01, 0.25, 0.6, 0.8, 1, 1.5, 1.8, 2.5, 3.6, 4.5, 5.4, 6, 12})
        record("log", true, i / 2.0, i / 2.0 + length);
    }
    for (int delta = 0; delta < 64; delta++) {
      double start = -2147483648d - delta;
      for (int width = 5; width <= 9; width++) record("negative", false, start, start + width);
    }
    if (args.length == 0) return;
    if (!args[0].equals("repaired")) throw new IllegalArgumentException();
    for (int delta = 0; delta < 64; delta++) {
      double start = 2147483648d + delta;
      for (int width = 5; width <= 9; width++) record("positive", false, start, start + width);
    }
    for (int i = -24; i <= 24; i++) {
      double start = i + 0.5;
      record("narrow", true, start, start + 1e-9);
    }
    for (double x : new double[] {-3, 3, -3e-90, 3e-90, -3e90, 3e90}) {
      double y = x;
      for (int i = 0; i < 48; i++) {
        y = Math.nextUp(y);
        record("adjacent", false, x, y);
      }
    }
    record("coincident", true, 0, Double.MIN_VALUE);
  }
}
