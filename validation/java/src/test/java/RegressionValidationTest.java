import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.regression.linear.pls.*;
import com.actelion.research.util.datamodel.*;
import java.util.*;
import org.junit.jupiter.api.Test;

@SuppressWarnings("deprecation")
class RegressionValidationTest {
  private static final boolean PIN = true;
  private static final double EPS = 1e-7;

  static ModelXYIndex data(int... xs) {
    var data = new ModelXYIndex();
    data.X = new Matrix(xs.length, 2);
    data.Y = new Matrix(xs.length, 1);
    for (int i=0; i<xs.length; i++) {
      int x = xs[i];
      data.X.set(i,0,x);
      data.X.set(i,1,x*x);
      data.Y.set(i,0,5+2*x+3*x*x);
    }
    return data;
  }

  static Set<Integer> keys(Matrix x, Matrix y) {
    Set<Integer> result = new TreeSet<>();
    for (int i=0; i<x.rows(); i++) {
      int t = (int)x.get(i,0);
      assertTrue(result.add(t));
      assertEquals(t*t,x.get(i,1));
      assertEquals(5+2*t+3*t*t,y.get(i,0));
    }
    return result;
  }

  @Test
  void validation() {
    assertAll(this::heldOutRows, this::scoreUsesPrediction, this::requestedFactors);
  }

  void heldOutRows() {
    var d = data(-4,-3,-2,-1,1,2,3,4);
    var all = keys(d.X,d.Y);
    var split = new ModelXYCrossValidation(new ModelXY(d.X,d.Y));
    for (int leave = 1; leave <= 7; leave++) {
      split.setFractionLeaveOut(leave/8.0);
      for (int rep=0; rep<16; rep++) {
        split.next();
        var train = keys(split.getXtrain(), split.getYtrain());
        var test = keys(split.getXtest(), split.getYtest());
        assertEquals(leave,test.size());
        assertEquals(8-leave,train.size());
        var both = new HashSet<>(test);
        both.retainAll(train);
        assertEquals(PIN ? Math.min(leave,8-leave) : 0, both.size());
        train.addAll(test);
        if (!PIN) assertEquals(all,train);
      }
    }
  }

  @Test
  void directPrediction() {
    var d = new ModelXYIndex();
    d.X = new Matrix(new double[][]{{1},{2},{3},{4}});
    d.Y = new Matrix(new double[][]{{7},{9},{11},{13}});
    for (boolean center : new boolean[]{false,true}) {
      var p = new ParameterPLS(1);
      p.setCenterData(center);
      var model = new PLSRegressionModelCalculator(p);
      var train = model.createModel(d);
      assertSame(train,model.getYHat());
      assertEquals(2,model.getB().get(0,0),1e-12);
      for (int i=0; i<4; i++) assertEquals(7+2*i,train.get(i,0),1e-12);
      assertEquals(15,model.calculateYHat(new double[]{5}),1e-12);
      assertEquals(15,model.calculateYHat(new byte[]{5}),1e-12);
      assertEquals(15,model.calculateYHat(new int[]{5}),1e-12);
      var test = new Matrix(new double[][]{{5},{6}});
      var raw = model.calculateYHatWithoutDeCentering(test);
      assertEquals(10,raw.get(0,0),1e-12);
      assertEquals(12,raw.get(1,0),1e-12);
      assertEquals(5,test.get(0,0));
      assertEquals(1,d.X.get(0,0));
      assertEquals(7,d.Y.get(0,0));
    }
  }

  void scoreUsesPrediction() {
    for (int intercept : new int[]{-11,0,5}) {
      var d = new ModelXYIndex();
      d.X = new Matrix(new double[][]{{1},{2},{3},{4}});
      d.Y = new Matrix(4,1);
      for (int i=0; i<4; i++) d.Y.set(i,0,intercept+2*(i+1));
      for (boolean center : new boolean[]{false,true}) {
        var model = new PLSRegressionModelCalculator();
        model.setCenterData(center);
        model.setFactors(1);
        model.createModel(d);
        var x = new Matrix(new double[][]{{5},{6}});
        var y = new Matrix(new double[][]{{intercept+10},{intercept+12}});
        var prediction = model.calculateYHat(x);
        assertEquals(y.get(0,0),prediction.get(0,0),1e-12);
        assertEquals(y.get(1,0),prediction.get(1,0),1e-12);
        var error = model.calculateModelErrorTest(x,y);
        double offset = PIN && center ? intercept : 0;
        assertEquals(Math.abs(offset),error.error,1e-12);
        assertEquals(2*offset*offset,error.errSumSquared,1e-10);
        y.set(1,0,intercept+14);
        assertEquals((Math.abs(offset)+Math.abs(offset+2))/2,
                     model.calculateModelErrorTest(x,y).error,1e-12);
      }
    }
  }

  static final int[] XS = {-4,-3,-2,-1,1,2,3,4};

  @Test
  void allSplits() {
    for (int i : XS)
      for (int j : XS) {
        if (i>=j) continue;
        var train = data(Arrays.stream(XS).filter(k -> k!=i && k!=j).toArray());
        var test = data(i,j);
        for (int factors : new int[]{1,2}) {
          var model = new PLSRegressionModelCalculator(new ParameterPLS(factors));
          model.createModel(train);
          var prediction = model.calculateYHat(test.X);
          double error = 0;
          for (int k=0; k<2; k++) error += Math.abs(prediction.get(k,0)-test.Y.get(k,0))/2;
          if (factors == 1) assertTrue(error > .01);
          else {
            assertEquals(2,model.getB().get(0,0),EPS);
            assertEquals(3,model.getB().get(1,0),EPS);
            assertEquals(0,error,EPS);
          }
        }
      }
  }

  void requestedFactors() {
    var d = data(XS);
    var cv = new SimPLSLMOValidation(d.X,d.Y);
    cv.setFractionLeaveOut(.25);
    cv.setNumRepetitions(3);
    cv.setCenterData(true);
    cv.setNumFactors(1);
    double single = cv.calculateMedianTestError();
    cv.setNumFactors(2);
    double pair = cv.calculateMedianTestError();
    if (PIN) assertEquals(5,single,EPS);
    else assertTrue(single>.01);
    assertEquals(PIN ? 5 : 0,pair,EPS);
    if (!PIN) {
      var opt = new RegressionModelCalculatorOptimumFactors();
      opt.setCenterData(true);
      var fit = opt.calculateModel(d,1,2);
      assertEquals(2,opt.getFactorsMin());
      assertEquals(0,fit.error,EPS);
      assertEquals(2,opt.getB().get(0,0),EPS);
      assertEquals(d.Y.rows(),opt.getYHat().rows());
    }
  }
}
