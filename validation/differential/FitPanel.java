import com.actelion.research.util.*;
import java.util.*;

public class FitPanel {
  static class Cubic extends FittingFunction {
    final int[] powers;

    Cubic(int[] p) {
      powers = p;
    }

    public double fittingFunction(double x, double[] a, double[] deriv, int n) {
      double y = 0;
      for (int j = 0; j < n; j++) {
        deriv[j] = Math.pow(x, powers[j]);
        y += a[j] * deriv[j];
      }
      return y;
    }
  }

  static void masks() throws Exception {
    double[] x = {-2, -1, 0, 1, 2}, y = {-23, -2, 1, 10, 49};
    for (int code = 0; code < 256; code++) {
      int[] powers = {code / 64, code / 16 % 4, code / 4 % 4, code % 4};
      if (Arrays.stream(powers).distinct().count() != 4) continue;
      for (int mask = 1; mask < 16; mask++)
        for (int mode = 0; mode < 2; mode++) {
          double[] sig = mode == 0 ? new double[] {1, 1, 1, 1, 1} : new double[] {1, 2, 1, 2, 3};
          double[] a = new double[4];
          int[] fit = new int[4];
          for (int i = 0; i < 4; i++) {
            fit[i] = (mask >> i) & 1;
            if (fit[i] == 0) a[i] = powers[i] + 1;
          }
          double[][] cov = new double[4][4], alpha = new double[4][4];
          var solver = new NumericalRecipes();
          var fn = new Cubic(powers);
          fn.alamda = -1;
          for (int i = 0; i < 12; i++) solver.mrqmin(x, y, sig, 5, a, fit, 4, cov, alpha, fn);
          fn.alamda = 0;
          solver.mrqmin(x, y, sig, 5, a, fit, 4, cov, alpha, fn);
          System.out.print("mask " + code + " " + mask + " " + mode + " " + fn.chisq);
          for (double e : a) System.out.print(" " + e);
          for (double[] row : cov) for (double e : row) System.out.print(" " + e);
          System.out.println();
        }
    }
  }

  static void lines() throws Exception {
    var solver = new NumericalRecipes();
    for (int h = 0; h < 81; h++)
      for (int mode : new int[] {0, 1, -1}) {
        double[] sig = {1 + h / 27, 1 + h / 9 % 3, 1 + h / 3 % 3, 1 + h % 3};
        solver.fit(new double[] {0, 1, 2, 3}, new double[] {1, 3, 5, 8}, 4, sig, mode);
        System.out.print("line " + h + " " + mode);
        for (String key : new String[] {"a", "b", "chi2", "siga", "sigb", "q"}) {
          var f = NumericalRecipes.class.getDeclaredField("_fit_" + key);
          f.setAccessible(true);
          System.out.print(" " + f.getDouble(solver));
        }
        System.out.println();
      }
  }

  public static void main(String[] args) throws Exception {
    lines();
    masks();
  }
}
