import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.regression.ModelError;
import com.actelion.research.calc.regression.linear.pls.*;
import com.actelion.research.util.datamodel.ModelXYIndex;
import java.util.List;
import org.junit.jupiter.api.Test;

class PredictionErrorTest {
  private static final boolean PIN = true;
  private static final double EPS = 2e-14;

  private static Matrix observed() {
    return new Matrix(new double[][] {{2, 4}, {6, 8}});
  }

  private static Matrix fitted() {
    return new Matrix(new double[][] {{4, 1}, {8, 8}});
  }

  @Test
  void residuals() {
    Matrix y = observed(), prediction = fitted();
    var e = ModelError.calculateError(y, prediction);
    assertEquals(1.75, e.error);
    assertEquals(2, e.errorMedian);
    assertEquals(0, e.errMin);
    assertEquals(3, e.errMax);
    assertEquals(17, e.errSumSquared);
    assertEquals(25. / 48, e.errorRelative, EPS);
    assertEquals(13. / 24, e.errorRelativeMedian, EPS);
    double weighted = (1 / Math.log10(12) + .75 / Math.log10(14) + 1 / (3 * Math.log10(16))) / 4;
    assertEquals(weighted, e.errorRelativeWeighted, EPS);
    // Cross-product 19, squared lengths 20 and 34.75. Predicted midranks 2,1,3.5,3.5.
    assertEquals(361. / 695, e.corrSquared, EPS);
    assertEquals(49. / 90, e.corrSquaredSpearman, EPS);
    assertEquals(0, e.nNotFiniteRelError);
    assertFalse(e.classification);
    assertNull(e.precisionAndRecall);
    assertTrue(e.toString().contains("errRelativeMedian="));
    assertEquals(2, ModelError.getRelativeError(0, 2e-4));
    assertEquals(.5, ModelError.getRelativeError(-5e-5, 0));
    assertEquals(1, ModelError.getRelativeError(1e-4, 0));
    assertEquals(.25, ModelError.getRelativeError(-4, -3));
    assertArrayEquals(observed().getArray(), y.getArray());
    assertArrayEquals(fitted().getArray(), prediction.getArray());
  }

  @Test
  void threshold() {
    var hi = ModelError.calculateError(observed(), fitted(), 4, true);
    var lo = ModelError.calculateError(observed(), fitted(), 4, false);
    assertTrue(hi.classification);
    assertTrue(lo.classification);
    assertEquals(hi.error, lo.error);
    var above = hi.precisionAndRecall;
    assertEquals(2, above.truePositive);
    assertEquals(0, above.trueNegative);
    assertEquals(1, above.falsePositive);
    assertEquals(1, above.falseNegative);
    assertEquals(-1. / 3, above.calculateCohensKappa(), EPS);
    var below = lo.precisionAndRecall;
    assertEquals(2, below.truePositive);
    assertEquals(2, below.trueNegative);
    assertEquals(0, below.falsePositive);
    assertEquals(0, below.falseNegative);
    assertEquals(1, below.calculateCohensKappa());
    assertTrue(hi.toString().contains("kappa"));
  }

  @Test
  void foldSummary() {
    var a = ModelError.calculateError(observed(), fitted());
    var b = ModelError.calculateError(observed(), observed());
    var folds = List.of(a, b);
    assertEquals(List.of(1.75, 0.), ModelError.getError(folds));
    assertTrue(ModelError.getComparatorError().compare(a, b) > 0);
    assertEquals(0, ModelError.getComparatorError().compare(b, b));
    var average = ModelError.getErrorAverage(folds);
    assertEquals(.875, average.error);
    assertEquals(1.5, average.errMax);
    assertEquals(0, average.errMin);
    assertEquals((1 + 361. / 695) / 2, average.corrSquared, EPS);
    var failed = new ModelError();
    assertFalse(failed.isFailed());
    failed.setFailed();
    assertTrue(failed.isFailed());
    assertEquals("ModelError [error=failed]", failed.toString());
  }

  @Test
  void largeResiduals() {
    var train = new ModelXYIndex();
    train.X = new Matrix(new double[][] {{-2}, {-1}, {1}, {2}});
    train.Y = new Matrix(new double[][] {{-4}, {-2}, {2}, {4}});
    var model = new PLSRegressionModelCalculator(new ParameterPLS(1));
    model.createModel(train);
    for (double shift : new double[] {0x1p30, 2147483647., 0x1p31, 0x1p32}) {
      Matrix target =
          new Matrix(new double[][] {{shift - 4}, {shift - 2}, {shift + 2}, {shift + 4}});
      for (var e :
          List.of(
              ModelError.calculateError(target, train.Y),
              model.calculateModelErrorTest(train.X, target))) {
        assertEquals(shift, e.error);
        assertEquals(shift, e.errorMedian);
        assertEquals(shift, e.errMax);
        assertEquals(PIN ? Math.min(shift, Integer.MAX_VALUE) : shift, e.errMin);
      }
    }
  }
}
