import java.util.*;
import smile.math.Math;

// Independent controls for combinations of the Smile vector reviews.
public final class VectorScaleFlow {
  static void require(boolean b) {
    if (!b) throw new AssertionError();
  }

  static boolean near(double got, double exact) {
    return StrictMath.abs(got - exact) <= 16 * StrictMath.ulp(exact);
  }

  static final Map<String, Integer> misses = new LinkedHashMap<>();

  static void observe(String name, boolean ok) {
    misses.merge(name, ok ? 0 : 1, Integer::sum);
  }

  static void expected(String name, int count) {
    if (misses.get(name) != count)
      throw new AssertionError(name + " expected " + count + " observed " + misses.get(name));
  }

  static void integers() {
    for (int k : new int[] {29, 30}) {
      int a = 1 << k;
      int[] x = {a - 1, a, a + 1}, y = {a + 1, a, a - 1};
      observe("spread", Math.var(x) == 1.);
      try {
        observe("pearsonInt", near(Math.cor(x, y), -1));
      } catch (ArithmeticException ex) {
        if (!ex.getMessage().startsWith("Sum overflow:")) throw ex;
        observe("pearsonInt", false);
      }
    }
    // Displacement 2^31+1. Check a product and a distance separately.
    int lo = Integer.MIN_VALUE, hi = Integer.MAX_VALUE;
    int[] x = {lo, 0, hi};
    observe("mad", Math.mad(x.clone()) == hi);
    observe("separation", Math.distance(new int[] {lo}, new int[] {1}) == 2147483649.);
    observe("square", Math.dot(new int[] {lo}, new int[] {lo}) == 0x1p62);
    observe("order", near(Math.kendall(x, new int[] {-1, 0, 1}), 1.));
  }

  static void scaled() {
    for (int e : new int[] {-400, -300, -260, -245, -100, -5, 0, 40, 100, 245, 260, 300, 400}) {
      double u = StrictMath.scalb(1., e), a = StrictMath.scalb(1., e + 32);
      double[] x = {a - u, a, a + u}, y = {a + u, a, a - u};
      // Centred residuals are ±u,0. Every product and the expected sample variance is exact.
      require(Math.cov(x, y) == -u * u);
      observe("varTranslated", Math.var(x) == u * u);
      observe("pearsonTranslated", near(Math.cor(x, y), -1.));
      double[] q = {-u, 0, u};
      observe("pearsonCentered", near(Math.cor(q, q), 1.));
      if (e >= 0) {
        double[][] z = {{a - u, a + u}, {a, a}, {a + u, a - u}};
        Math.scale(z, -1., 1.);
        observe("range", z[0][0] == -1. && z[0][1] == 1. && z[1][0] == 0. && z[2][0] == 1.);
        require(
            near(
                Math.cor(
                    new double[] {z[0][0], z[1][0], z[2][0]},
                    new double[] {z[0][1], z[1][1], z[2][1]}),
                -1.));
      }
    }
    for (int e : new int[] {-800, -600, 600, 800}) {
      double u = StrictMath.scalb(1., e);
      double[] q = {-u, 0, u};
      Math.unitize2(q);
      observe("direction", near(q[2], 1 / StrictMath.sqrt(2.)) && near(Math.cor(q, q), 1.));
    }
  }

  static double[] row(int id) {
    double[] x = new double[3];
    for (int i = 0; i < 3; i++, id /= 5) x[i] = (id % 5 - 2) * 0.125;
    return x;
  }

  static int cross(double[] x, double[] y) {
    int s = 0;
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < i; j++) s += (int) ((x[i] - x[j]) * 8) * (int) ((y[i] - y[j]) * 8);
    return s;
  }

  static void ordinary() {
    // Exact pair differences on a five-point dyadic grid, including ties and constants.
    int deltas = 0, nonzero = 0;
    for (int i = 0; i < 125; i++)
      for (int j = 0; j < 125; j++) {
        double[] x = row(i), y = row(j);
        int xx = cross(x, x), yy = cross(y, y), xy = cross(x, y);
        double expected = xy / (64. * 6), got = Math.cov(x, y);
        require(StrictMath.abs(got - expected) <= 8 * StrictMath.ulp(1. / 16));
        require(got == Math.cov(y, x));
        double r = Math.cor(x, y);
        if (xx * yy == 0) require(Double.isNaN(r));
        else require(StrictMath.abs(r - xy / StrictMath.sqrt(xx * yy)) <= 16 * StrictMath.ulp(1.));
        // Capture ordinary-path drift against the previous implementation separately.
        double old = 0, mx = (x[0] + x[1] + x[2]) / 3., my = (y[0] + y[1] + y[2]) / 3.;
        for (int k = 0; k < 3; k++) old += (x[k] - mx) * (y[k] - my);
        if (Double.doubleToLongBits(got) != Double.doubleToLongBits(old / 2)) {
          deltas++;
          if (xy != 0) nonzero++;
        }
      }
    System.out.println("ordinary=15625 changed=" + deltas + " changedNonzero=" + nonzero);
  }

  public static void main(String[] args) {
    integers();
    scaled();
    ordinary();
    double a = 0x1p52;
    double[] x = {a, a + 1, a + 1}, y = {a + 1, a, a + 1};
    observe("residual", near(Math.cov(x, y), -1. / 6));
    observe("linked", near(Math.cor(x, y), -.5));
    System.out.println(misses);
    if (args.length == 0) return;
    int mask = Integer.parseInt(args[0]);
    boolean array = (mask & 1) != 0,
        vector = (mask & 2) != 0,
        range = (mask & 4) != 0,
        cor = (mask & 8) != 0,
        residual = (mask & 16) != 0;
    expected("spread", vector ? 0 : 2);
    expected("pearsonInt", vector ? (array ? 0 : 1) : 2);
    expected("mad", array ? 0 : 1);
    expected("separation", vector ? 0 : 1);
    expected("square", array ? 0 : 1);
    expected("order", cor ? 0 : 1);
    expected("varTranslated", vector ? 0 : 13);
    expected("pearsonTranslated", vector ? (cor ? 0 : 5) : 13);
    expected("pearsonCentered", cor ? 0 : 5);
    expected("range", range ? 0 : 7);
    expected("direction", range ? 0 : 4);
    expected("residual", residual ? 0 : 1);
    expected("linked", residual && vector ? 0 : 1);
  }
}
