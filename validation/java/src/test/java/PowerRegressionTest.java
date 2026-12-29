import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.regression.*;
import com.actelion.research.calc.regression.linear.pls.boxcox.*;
import com.actelion.research.util.datamodel.ModelXYIndex;
import org.junit.jupiter.api.Test;

class PowerRegressionTest {
  private static final boolean PIN = true;

  private static ModelXYIndex data(double power) {
    var train = new ModelXYIndex();
    train.X = new Matrix(new double[][] {{1}, {2}, {3}, {4}});
    train.Y = new Matrix(4, 1);
    for (int i = 0; i < 4; i++) train.Y.set(i, 0, Math.pow(i + 2, power));
    return train;
  }

  @Test
  void restoredUnits() {
    var model = new PLSBoxCoxY();
    assertEquals(.6, model.getLambda());
    model.setFactors(1);
    for (double power : new double[] {2, 1}) {
      model.setLambda(1 / power);
      var train = data(power);
      ICalculateModel fitted = model;
      assertSame(model.getParameter(), fitted.getParameter());
      fitted.createModel(train);
      ICalculateYHat predictor = fitted;
      var prediction = predictor.calculateYHat(train.X);
      for (int i = 0; i < 4; i++) {
        double expected = Math.pow(i + 2, power);
        assertEquals(expected, train.Y.get(i, 0));
        assertEquals(expected, prediction.get(i, 0), 1e-12);
        assertEquals(expected, predictor.calculateYHat(new double[] {i + 1}), 1e-12);
      }
      assertEquals(Math.pow(6, power), model.calculateYHat(new double[] {5}), 1e-12);
    }
  }

  @Test
  void modelPaths() {
    assertEquals(.6, new PLSBoxCoxY(new ParameterPLSBoxCox(1)).getLambda());
    var zero = new ParameterPLSBoxCox(1);
    zero.setLambda(0);
    assertEquals(PIN ? .6 : 0, new PLSBoxCoxY(zero).getLambda());
    var config = new ParameterPLSBoxCox(1);
    config.setLambda(.5);
    var model = new PLSBoxCoxY(config);
    assertEquals(PIN ? .6 : .5, model.getLambda());
    assertEquals(PIN ? .6 : .5, config.getLambda());
    for (double power : new double[] {2, 1}) {
      model.setLambda(1 / power);
      var train = data(power);
      var fit = model.createModel(train);
      assertSame(fit, model.getYHat());
      for (int i = 0; i < 4; i++) {
        double expected = PIN ? power * (i + 1) : Math.pow(i + 2, power);
        assertEquals(expected, fit.get(i, 0), 1e-12);
        assertEquals(expected, model.getYHat().get(i, 0), 1e-12);
      }
      double expected = PIN ? power * 5 : Math.pow(6, power);
      assertEquals(expected, model.calculateYHat(new byte[] {5}), 1e-12);
      assertEquals(expected, model.calculateYHat(new int[] {5}), 1e-12);
      assertEquals(Math.pow(6, power), model.calculateYHat(new double[] {5}), 1e-12);
    }
  }
}
