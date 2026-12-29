import com.actelion.research.util.NumericalRecipes;
import java.io.*;
import java.util.Arrays;

/** Binary records for scripts/svd_panel.py. One output per input in original order. */
public class SvdPanel {
  private static void write(DataOutputStream out, double[] values) throws IOException {
    for (double value : values) {
      if (!Double.isFinite(value)) throw new ArithmeticException("nonfinite SVD result");
      out.writeDouble(value);
    }
  }

  private static void batch(DataInputStream in, DataOutputStream out, int count) throws Exception {
    int m = in.readInt(), n = in.readInt();
    if (m < n || n < 1 || m > 16 || count < 1 || count > 1000000)
      throw new IOException("invalid matrix batch");
    double[][] u = new double[m][n], v = new double[n][n];
    double[] w = new double[n], b = new double[m], x = new double[n];
    for (int record = 0; record < count; record++) {
      for (double[] row : u) for (int j = 0; j < n; j++) row[j] = in.readDouble();
      Arrays.fill(w, Double.NaN);
      for (double[] row : v) Arrays.fill(row, Double.NaN);
      NumericalRecipes.svdcmp(u, m, n, w, v);
      write(out, w);
      for (double[] row : u) write(out, row);
      for (double[] row : v) write(out, row);
      // Solve first with exactly the returned values, then with a caller-side cutoff.
      double cutoff = Arrays.stream(w).max().getAsDouble() * m * Math.ulp(1.0);
      for (int mode = 0; mode < 2; mode++) {
        if (mode == 1) for (int j = 0; j < n; j++) if (w[j] <= cutoff) w[j] = 0;
        for (int i = 0; i < m; i++) {
          Arrays.fill(x, Double.NaN);
          b[i] = 1;
          NumericalRecipes.svbksb(u, w, v, m, n, b, x);
          b[i] = 0;
          write(out, x);
        }
      }
    }
  }

  public static void main(String[] args) throws Exception {
    try (DataInputStream in = new DataInputStream(new BufferedInputStream(new FileInputStream(args[0])));
        DataOutputStream out =
            new DataOutputStream(new BufferedOutputStream(new FileOutputStream(args[1])))) {
      for (int count; (count = in.readInt()) != -1; ) batch(in, out, count);
      if (in.read() != -1) throw new IOException("trailing input bytes");
    }
  }
}
