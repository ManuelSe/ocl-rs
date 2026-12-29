import com.actelion.research.calc.*;
import com.actelion.research.calc.regression.knn.*;
import com.actelion.research.util.datamodel.*;

class KnnSweep {
  static final double[][] x = {{1, 0}, {4, 3}, {3, 4}, {5, 12}, {0, 1}};
  static final double[] s = {1, 0.8f, 0.6f, 5f / 13, 0.01};
  static final double[] y = {9, 7, 5, 3, 1};
  static int total, bad;

  static void go(int[] p, int step) throws Exception {
    if (step < p.length) {
      for (int i = 0; i < p.length; i++) {
        boolean used = false;
        for (int j = 0; j < step; j++) if (p[j] == i) used = true;
        if (!used) {
          p[step] = i;
          go(p, step + 1);
        }
      }
      return;
    }
    double[][] X = new double[p.length][], Y = new double[p.length][1];
    for (int i = 0; i < p.length; i++) {
      X[i] = x[p[i]];
      Y[i][0] = y[p[i]];
    }
    for (int k = 1; k <= 5; k++) {
      var model = new KNNRegression();
      model.setNeighbours(k);
      var train = model.createModel(new ModelXYIndex(new Matrix(X), new Matrix(Y)));
      double query = model.calculateYHat(new Matrix(new double[][] {{1, 0}})).get(0, 0);
      double scalar = model.calculateYHat(new double[] {1, 0});
      double sum = 0, wsum = 0;
      for (int i = 0; i < k; i++) {
        sum += s[i];
        wsum += s[i] * y[i];
      }
      if (Math.abs(wsum / sum - query) > 1E-13) throw new AssertionError();
      total++;
      if (scalar != query) bad++;
      System.out.print(query);
      for (int i = 0; i < p.length; i++) System.out.print(" " + train.get(i, 0));
      System.out.println();
    }
  }

  public static void main(String[] args) throws Exception {
    go(new int[5], 0);
    System.err.println("Scalar mismatches " + bad + " of " + total);
    if (total != 600 || bad != Integer.parseInt(args[0])) throw new AssertionError();
  }
}
