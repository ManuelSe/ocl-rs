import java.util.Arrays;
import java.util.Random;
import smile.math.Math;

public class MatrixLocation {
  private static long coMoment(int[] a, int[] b) {
    long result = 0;
    for (int i = 0; i < a.length; i++)
      for (int j = 0; j < i; j++) result += (long) (a[i] - a[j]) * (b[i] - b[j]);
    return result;
  }

  private static double scale(double a, int exponent) {
    return java.lang.Math.scalb(a, exponent);
  }

  private static boolean close(double actual, double expected, double unit) {
    return java.lang.Math.abs(actual - expected) <= 5e-13 * unit;
  }

  private static boolean sample(int[] a, int[] b, int xScale, int yScale, double offset) {
    int n = a.length;
    double[][] data = new double[n][2];
    int raw = 0;
    for (int i = 0; i < n; i++) {
      data[i][0] = scale(offset + a[i], xScale);
      data[i][1] = scale(offset + b[i], yScale);
      raw += a[i] * b[i];
    }
    var before = Arrays.stream(data).map(double[]::clone).toArray(double[][]::new);
    long xx = coMoment(a, a), yy = coMoment(b, b), xy = coMoment(a, b);
    if (xx == 0 || yy == 0) throw new AssertionError();
    double norm = java.lang.Math.sqrt(xx * yy);
    double denominator = n * (n - 1.0);
    var cov = Math.cov(data);
    var corr = Math.cor(data);
    var ref = new double[] {scale(offset, xScale), scale(offset, yScale)};
    var known = Math.cov(data, ref);
    var knownR = Math.cor(data, ref);
    int ax = 0, by = 0;
    for (int i = 0; i < n; i++) {
      ax += a[i] * a[i];
      by += b[i] * b[i];
    }
    double unit = scale(norm / denominator, xScale + yScale);
    if (!Arrays.deepEquals(before, data)
        || !Arrays.equals(ref, new double[] {scale(offset, xScale), scale(offset, yScale)})
        || known[0][1] != scale(raw / (n - 1.0), xScale + yScale)
        || !close(knownR[0][1], raw / java.lang.Math.sqrt(ax * by), 1)
        || cov[0][1] != cov[1][0]
        || corr[0][1] != corr[1][0]) throw new AssertionError("fixed mean, symmetry or mutation");
    return close(cov[0][1], scale(xy / denominator, xScale + yScale), unit)
        && close(
            cov[0][0], scale(xx / denominator, 2 * xScale), scale(xx / denominator, 2 * xScale))
        && close(
            cov[1][1], scale(yy / denominator, 2 * yScale), scale(yy / denominator, 2 * yScale))
        && close(corr[0][1], xy / norm, 1)
        && close(corr[0][0], 1, 1)
        && close(corr[1][1], 1, 1);
  }

  private static void constants() {
    double worst = 0;
    int exact = 0, finite = 0, negative = 0, nonzero = 0;
    for (int n = 3; n <= 256; n++)
      for (double x : new double[] {0.01, 0.1, 0.2, 3.14, 42.2, 1e90, 1e-90, 1.23e12}) {
        double[][] a = new double[n][2];
        for (int i = 0; i < n; i++) {
          a[i][0] = x;
          a[i][1] = i;
        }
        double[][] c = Math.cov(a);
        double[][] q = Math.cor(a);
        if (c[0][0] == 0) exact++;
        if (c[0][1] != 0) nonzero++;
        worst = java.lang.Math.max(worst, java.lang.Math.abs(c[0][1]) / (x * n));
        if (c[0][0] < 0) negative++;
        if (Double.isFinite(q[0][1])) finite++;
      }
    System.out.println(
        "scaled="
            + worst
            + " exact="
            + exact
            + " offdiag="
            + nonzero
            + " negative="
            + negative
            + " finite="
            + finite);
  }

  public static void main(String[] args) {
    constants();
    var rng = new Random(42711);
    int[] bad = new int[3];
    int total = 0;
    double[] offsets = {0, 0x1p30, 0x1p52};
    for (int n : new int[] {3, 4, 5, 8, 11, 17, 31}) {
      for (int i = 0; i < 64; i++) {
        int[] a = rng.ints(n, -7, 8).toArray(), b = rng.ints(n, -7, 8).toArray();
        a[0] = b[1] = 0;
        a[1] = b[0] = 1;
        for (int x : new int[] {-400, 0, 400})
          for (int y : new int[] {-400, 0, 400}) {
            for (int k = 0; k < offsets.length; k++) if (!sample(a, b, x, y, offsets[k])) bad[k]++;
            total++;
          }
      }
    }
    System.out.println(total + " per offset, mismatches " + Arrays.toString(bad));
    if (args.length == 1 && !Arrays.toString(bad).equals(args[0]))
      throw new AssertionError("unexpected sample result");
  }
}
