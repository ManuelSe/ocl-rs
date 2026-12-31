import com.actelion.research.util.DoubleFormat;
import java.util.Random;

public class FiniteGrid {
  public static void main(String[] args) {
    var r = new Random(851921);
    for (int n = 1; n <= 14; n++) {
      for (int i = 0; i < 1024; i++) {
        double value;
        do value = Double.longBitsToDouble(r.nextLong());
        while (!Double.isFinite(value));
        System.out.println(
            DoubleFormat.toString(value, n, true) + " " + DoubleFormat.toString(value, n, false));
      }
      for (double d :
          new double[] {
            0.0, -0.0, Double.MIN_VALUE, Double.MAX_VALUE, Double.NaN, Double.POSITIVE_INFINITY
          })
        System.out.println(
            DoubleFormat.toString(d, n, true) + " " + DoubleFormat.toString(d, n, false));
    }
  }
}
