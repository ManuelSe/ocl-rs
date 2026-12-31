import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.regression.svm.*;
import com.actelion.research.util.datamodel.ModelXYIndex;
import org.junit.jupiter.api.Test;
import org.machinelearning.svm.libsvm.svm_parameter;

class CubeSvrTest {
  static final double TOL = 1e-8;

  private static SVMRegression model(int shift, double cost, int shrink) {
    var parameters = SVMParameterHelper.standard();
    parameters.svm_type = svm_parameter.EPSILON_SVR;
    parameters.eps = 1e-10;
    parameters.p = .25;
    parameters.C = cost;
    parameters.shrinking = shrink;
    var model = new SVMRegression(new ParameterSVM(parameters));
    model.setGamma(shift * Math.log(2));
    model.setNu(.375);
    return model;
  }

  private static double[] corner(int d, int i) {
    double[] x = new double[d];
    for (int j = 0; j < d; j++) x[j] = (i >>> j) & 1;
    return x;
  }

  // Sum over all binary corners by factoring the signed kernel into d terms.
  private static double contrast(int mask, int shift, double[] x) {
    double result = 1;
    for (int j = 0; j < x.length; j++) {
      int a = (int) x[j], b = 1 - a;
      double left = Math.scalb(1., -shift * a * a);
      double right = Math.scalb(1., -shift * b * b);
      result *= (mask & (1 << j)) == 0 ? left + right : left - right;
    }
    return result;
  }

  static double check(int d, int mask, int shift, double cost, int reverse, int shrink) {
    int n = 1 << d;
    var train = new ModelXYIndex();
    double[][] x = new double[n][], y = new double[n][1];
    for (int row = 0; row < n; row++) {
      int i = reverse == 0 ? row : n - 1 - row;
      x[row] = corner(d, i);
      y[row][0] = 3 + (Integer.bitCount(mask & i) % 2 == 0 ? 1.25 : -1.25);
    }
    train.X = new Matrix(x);
    train.Y = new Matrix(y);
    var m = model(shift, cost, shrink);
    var fitted = m.createModel(train);
    assertNotNull(fitted);
    double lambda = contrast(mask, shift, new double[d]);
    double alpha = Math.min(cost, 1 / lambda);
    double worst = 0;
    for (int row = 0; row < n; row++) {
      double expected = 3 + Math.copySign(alpha * lambda, y[row][0] - 3);
      worst = Math.max(worst, Math.abs(expected - fitted.get(row, 0)));
    }
    double[][] query = new double[n * n][d];
    for (int i = 0; i < query.length; i++)
      for (int j = 0; j < d; j++) query[i][j] = ((i >>> (2 * j)) & 3) - 1;
    Matrix batch = m.calculateYHat(new Matrix(query));
    assertEquals(query.length, batch.rows());
    assertEquals(1, batch.cols());
    for (int i = 0; i < query.length; i++) {
      double expected = 3 + alpha * contrast(mask, shift, query[i]);
      double scalar = m.calculateYHat(query[i]);
      assertEquals(scalar, batch.get(i, 0));
      worst = Math.max(worst, Math.abs(expected - scalar));
    }
    assertTrue(worst < TOL, "mask " + mask + " error " + worst);
    return worst;
  }

  @Test
  void predictions() {
    for (int d = 1; d <= 4; d++)
      for (int mask = 1; mask < (1 << d); mask++)
        for (int shift : new int[] {1, 2})
          for (double c : new double[] {.0625, 32})
            for (int reverse = 0; reverse < 2; reverse++)
              for (int shrink = 0; shrink < 2; shrink++) check(d, mask, shift, c, reverse, shrink);
  }

  @Test
  void controls() {
    var p = SVMParameterHelper.standard();
    assertEquals(svm_parameter.C_SVC, p.svm_type);
    assertEquals(svm_parameter.RBF, p.kernel_type);
    assertEquals(3, p.degree);
    assertEquals(0, p.gamma);
    assertEquals(.5, p.nu);
    var a = model(1, 32, 0);
    var b = model(2, 32, 0);
    assertEquals(.375, a.getParameter().getNu());
    assertTrue(a.compareTo(b) < 0 && b.compareTo(a) > 0);
    a.setGamma(2 * Math.log(2));
    assertEquals(0, a.compareTo(b));
    a.setNu(.5);
    assertTrue(a.compareTo(b) > 0);
    assertEquals(.375, b.getParameter().getNu());
    assertTrue(b.getParameter().toString().contains("kernel_type=RBF"));
  }
}
