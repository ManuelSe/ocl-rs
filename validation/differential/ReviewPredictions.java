import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.regression.linear.pls.*;
import com.actelion.research.util.datamodel.*;
import java.util.*;

public class ReviewPredictions {
  static final double[][] rows = {{-4, 4, 6}, {-4, 6, 4}, {4, 4, 14}, {4, 6, 16}};

  static ModelXYIndex train(int omit) {
    var d = new ModelXYIndex();
    d.X = new Matrix(omit < 0 ? 4 : 3, 2);
    d.Y = new Matrix(d.X.rows(), 1);
    int r = 0;
    for (int i = 0; i < 4; i++)
      if (i != omit) {
        d.X.set(r, 0, rows[i][0]);
        d.X.set(r, 1, rows[i][1]);
        d.Y.set(r++, 0, rows[i][2]);
      }
    return d;
  }

  static void require(boolean ok) {
    if (!ok) throw new AssertionError();
  }

  // Least-squares line on the single response-weighted predictor.
  static double line(ModelXYIndex d, double[] hold, boolean center) {
    double x = 0, z = 0, y = 0;
    for (int i = 0; i < 3; i++) {
      x += d.X.get(i, 0);
      z += d.X.get(i, 1);
      y += d.Y.get(i, 0);
    }
    x /= 3;
    z /= 3;
    y /= 3;
    double u = 0, v = 0;
    for (int i = 0; i < 3; i++) {
      double a = d.Y.get(i, 0) - (center ? y : 0);
      u += a * d.X.get(i, 0);
      v += a * d.X.get(i, 1);
    }
    double sum = 0, norm = 0;
    for (int i = 0; i < 3; i++) {
      double t = u * (d.X.get(i, 0) - x) + v * (d.X.get(i, 1) - z);
      sum += t * (d.Y.get(i, 0) - y);
      norm += t * t;
    }
    return y + (u * (hold[0] - x) + v * (hold[1] - z)) * sum / norm;
  }

  public static void main(String[] args) {
    int misses = 0;
    for (boolean center : new boolean[] {false, true}) {
      int wrong = 0;
      for (int k = 0; k < 4; k++) {
        var d = train(k);
        var r = rows[k];
        double predicted = line(d, r, center);
        require(center ? Math.abs(predicted - r[2]) < 3 : Math.abs(predicted - r[2]) > 5);
        for (int factors = 1; factors <= 2; factors++) {
          var model = new PLSRegressionModelCalculator();
          model.setCenterData(center);
          model.setFactors(factors);
          model.createModel(d);
          // A plane through the other corners must have zero mixed difference.
          double expected = factors == 1 ? predicted : r[2] - (k == 0 || k == 3 ? 4 : -4);
          var query = new Matrix(new double[][] {{r[0], r[1]}});
          require(Math.abs(model.calculateYHat(query).get(0, 0) - expected) < 1e-8);
          for (int delta : new int[] {0, 3}) {
            var score =
                model.calculateModelErrorTest(query, new Matrix(new double[][] {{r[2] + delta}}));
            double error = Math.abs(expected - r[2] - delta);
            if (!(Math.abs(score.error - error) < 1e-8
                && Math.abs(score.errSumSquared - error * error) < 1e-8)) wrong++;
          }
        }
      }
      System.out.println("center=" + center + " wrong scores=" + wrong + "/16");
      misses += wrong;
    }
    // Repeated predictors need not identify rows. The response labels distinguish them.
    var d = train(-1);
    for (int i = 0; i < 4; i++) d.X.set(i, 1, 0);
    var cv = new ModelXYCrossValidation(new ModelXY(d.X, d.Y));
    for (double fraction : new double[] {.25, .5, .75}) {
      cv.setFractionLeaveOut(fraction);
      cv.next();
      Set<Double> seen = new HashSet<>();
      for (var y : List.of(cv.getYtrain(), cv.getYtest()))
        for (int i = 0; i < y.rows(); i++) seen.add(y.get(i, 0));
      System.out.println("fraction=" + fraction + " distinct rows=" + seen.size());
      if (!seen.equals(Set.of(6., 4., 14., 16.))) misses++;
    }
    if (misses != 0) throw new AssertionError("Invalid folds or scores, selector requires both.");
    for (boolean center : new boolean[] {false, true}) {
      var opt = new RegressionModelCalculatorOptimumFactors();
      opt.setCenterData(center);
      opt.calculateModel(train(-1), 1, 2);
      require(opt.getFactorsMin() == (center ? 1 : 2));
    }
  }
}
