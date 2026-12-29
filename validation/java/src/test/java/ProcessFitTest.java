import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.regression.gaussianprocess.ParameterGaussianProcess;
import com.actelion.research.util.datamodel.ModelXYIndex;
import java.io.*;
import java.util.*;
import java.util.concurrent.*;
import org.junit.jupiter.api.Test;
import smile.math.kernel.*;
import smile.regression.GaussianProcessRegression;

class ProcessFitTest {
  private static final boolean PIN = true;
  private static final double TOL = 5e-14;

  @SuppressWarnings("unchecked")
  private static GaussianProcessRegression<double[]> copy(GaussianProcessRegression<double[]> model)
      throws Exception {
    var out = new ByteArrayOutputStream();
    try (var w = new ObjectOutputStream(out)) {
      w.writeObject(model);
    }
    try (var r = new ObjectInputStream(new ByteArrayInputStream(out.toByteArray()))) {
      return (GaussianProcessRegression<double[]>) r.readObject();
    }
  }

  private static void odd(double scale, double lambda) throws Exception {
    var g = new GaussianKernel(scale);
    double[][] x = {{-scale}, {0}, {scale}};
    double[][] knots = {{scale}, {-scale}};
    double[] y = {-1, 0, 1};
    double r = Math.exp(-2);
    double a = 1 / (1 + lambda - r);
    var train = new GaussianProcessRegression.Trainer<>(g, lambda);
    var direct = train.train(x, y);
    var subset = train.train(x, y, knots);
    assertArrayEquals(new double[] {-a, 0, a}, direct.coefficients(), TOL);
    assertArrayEquals(new double[] {a, -a}, subset.coefficients(), TOL);
    for (var model : List.of(direct, subset, copy(direct), copy(subset))) {
      assertEquals(lambda, model.shrinkage());
      for (double z : new double[] {-2, -1, -.5, 0, .5, 1, 2}) {
        double expected =
            a * (Math.exp(-.5 * (z - 1) * (z - 1)) - Math.exp(-.5 * (z + 1) * (z + 1)));
        assertEquals(expected, model.predict(new double[] {z * scale}), TOL);
      }
    }
    assertArrayEquals(new double[] {-1, 0, 1}, y);
    assertEquals(scale, knots[0][0]);
  }

  @Test
  void oddResponse() throws Exception {
    for (double unit : new double[] {.125, 1, 8})
      for (double lambda : new double[] {0, .25, 2}) odd(unit, lambda);
  }

  @Test
  void oneRegressor() {
    // G=(−2,0,2)' and the inducing Gram entry is 4.
    MercerKernel<Double> linear = (x, y) -> x * y;
    Double[] x = {-1., 0., 1.}, t = {2.};
    double[] y = {-2, 0, 2};
    assertEquals(-2, linear.k(t[0], x[0]));
    for (double lambda : new double[] {0, .5, 1, 2}) {
      var fit = new GaussianProcessRegression<>(x, y, t, linear, lambda);
      double expected = 8 / (8 + 4 * lambda);
      assertArrayEquals(new double[] {expected}, fit.coefficients(), TOL);
      assertEquals(6 * expected, fit.predict(3.), TOL);
    }
    assertThrows(
        IllegalArgumentException.class, () -> new GaussianProcessRegression<>(x, y, t, linear, -1));
    assertThrows(
        IllegalArgumentException.class,
        () -> new GaussianProcessRegression<>(x, new double[] {1}, t, linear, 1));
    assertThrows(IllegalArgumentException.class, () -> new GaussianKernel(0));
    var g = new GaussianKernel(.5);
    assertTrue(g.toString().contains(String.format("%.4f", .5)));
    assertThrows(IllegalArgumentException.class, () -> g.k(new double[1], new double[2]));
  }

  @Test
  void wrapper() throws Exception {
    // Run seeded K-means on a separate thread to isolate Smile's thread-local generator.
    var work =
        new FutureTask<Void>(
            () -> {
              smile.math.Math.setSeed(23);
              var options = new ParameterGaussianProcess();
              var model =
                  new com.actelion.research.calc.regression.gaussianprocess
                      .GaussianProcessRegression(options);
              assertEquals(
                  0,
                  model.compareTo(
                      new com.actelion.research.calc.regression.gaussianprocess
                          .GaussianProcessRegression(options)));
              var d = new ModelXYIndex();
              for (int sign : new int[] {1, -1})
                for (double lambda : new double[] {.005, .5, 2}) {
                  model.setLambda(lambda);
                  d.X = new Matrix(new double[][] {{-sign}, {0}, {sign}});
                  d.Y = new Matrix(new double[][] {{-sign}, {0}, {sign}});
                  // Three distinct points and three centers. Width = (1 + 2 + 1) / 6.
                  double r = Math.exp(-4.5);
                  double alpha = 1 / (1 + lambda - r);
                  var fitted = model.createModel(d);
                  assertArrayEquals(
                      new double[] {-sign * alpha * (1 - r), 0, sign * alpha * (1 - r)},
                      fitted.getColAsDouble(0),
                      TOL);
                  var probe = new Matrix(new double[][] {{-.5}, {.5}});
                  double expected = alpha * (Math.exp(-.28125) - Math.exp(-2.53125));
                  assertArrayEquals(
                      new double[] {-expected, expected},
                      model.calculateYHat(probe).getColAsDouble(0),
                      TOL);
                  assertEquals(expected, model.calculateYHat(new double[] {.5}), TOL);
                }
              return null;
            });
    new Thread(work).start();
    work.get();
  }

  @Test
  void units() throws Exception {
    var extreme = new GaussianKernel(1e308);
    assertEquals(
        PIN ? Double.NaN : Math.exp(-2),
        extreme.k(new double[] {-1e308}, new double[] {1e308}),
        TOL);
    for (double width : new double[] {1e-200, 1e200}) {
      var g = new GaussianKernel(width);
      double[][] x = {{0}, {width}};
      double r = Math.exp(-.5);
      double w = 1 / (1.5 - r);
      assertEquals(PIN && width < 1 ? Double.NaN : 1, g.k(x[0], x[0]));
      assertEquals(PIN ? Double.NaN : r, g.k(x[0], x[1]), TOL);
      var fit = new GaussianProcessRegression<>(x, new double[] {1, -1}, g, .5);
      for (var m : List.of(fit, copy(fit))) {
        assertEquals(PIN ? Double.NaN : w, m.coefficients()[0], TOL);
        assertEquals(PIN ? Double.NaN : -w, m.coefficients()[1], TOL);
        assertEquals(PIN ? Double.NaN : w * (1 - r), m.predict(x[0]), TOL);
      }
    }
  }
}
