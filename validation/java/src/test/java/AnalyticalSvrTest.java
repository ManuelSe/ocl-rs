import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.ProgressController;
import com.actelion.research.calc.regression.svm.*;
import com.actelion.research.util.datamodel.ModelXYIndex;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.machinelearning.svm.libsvm.svm_parameter;
import org.machinelearning.svm.libsvm.svm_problem;

class AnalyticalSvrTest {
  private static final boolean PIN = true;
  private static final double FIT = 2e-7;

  private static ModelXYIndex groups(int spread) {
    var d = new ModelXYIndex();
    d.X = new Matrix(new double[][] {{1, 0}, {1, 0}, {1, 0}, {0, 1}, {0, 1}, {0, 1}});
    d.Y =
        new Matrix(
            new double[][] {{2 - spread}, {2}, {2 + spread}, {10 - spread}, {10}, {10 + spread}});
    return d;
  }

  private static svm_problem problem(ModelXYIndex train) {
    var d = new svm_problem();
    d.l = train.X.rows();
    d.x = Matrix2SVMNodeConverter.convert(train.X);
    d.y = train.Y.getColAsDouble(0);
    return d;
  }

  @Test
  void converter() {
    var x = new Matrix(new double[][] {{0, -2, 7}, {1.5, 0, 0}});
    var all = Matrix2SVMNodeConverter.convert(x);
    assertEquals(2, all.length);
    for (int i = 0; i < 2; i++) {
      var row = Matrix2SVMNodeConverter.convertSingleRow(x.getRow(i));
      assertEquals(1, row.length);
      for (int j = 0; j < 3; j++) {
        assertEquals(j, row[0][j].index);
        assertEquals(j, all[i][j].index);
        assertEquals(x.get(i, j), row[0][j].value);
        assertEquals(x.get(i, j), all[i][j].value);
        assertNotSame(row[0][j], all[i][j]);
      }
    }
    x.set(0, 1, 100);
    assertEquals(-2, all[0][1].value);
  }

  private static class Progress implements ProgressController {
    final List<String> stages = new ArrayList<>();
    int polls;
    boolean cancel;

    public void startProgress(String text, int min, int max) {
      stages.add(text);
    }

    public void stopProgress() {}

    public void updateProgress(int value) {}

    public void updateProgress(int value, String message) {}

    public void showErrorMessage(String text) {
      fail(text);
    }

    public boolean threadMustDie() {
      polls++;
      return cancel;
    }
  }

  @Test
  void manual() {
    var settings = SVMParameterHelper.regressionEpsilonSVR();
    settings.degree = 0;
    settings.C = 20;
    settings.gamma = .5;
    settings.p = .25;
    settings.eps = 1e-7;
    var options = new ParameterSVM(settings);
    var model = new SVMRegression(options);
    var progress = new Progress();
    model.setProgressController(progress);
    for (int epoch = 0; epoch < 2; epoch++) {
      var train = groups(0);
      var fit = model.createModel(train);
      assertSame(options, model.getParameter());
      assertEquals(.25, model.getParameter().getSvmParameter().p);
      assertEquals(1e-7, model.getParameter().getSvmParameter().eps);
      for (int i = 0; i < 6; i++) assertEquals(i < 3 ? 2.25 : 9.75, fit.get(i, 0), FIT);
      assertEquals(6, model.calculateYHat(new double[] {.5, .5}), FIT);
      assertEquals(List.of("Solve", "Calculate train data fit"), progress.stages);
      assertTrue(progress.polls > 6);
      progress.stages.clear();
    }
    progress.cancel = true;
    assertNull(model.createModel(groups(0)));
    progress.cancel = false;
    assertEquals(2.25, model.createModel(groups(0)).get(0, 0), FIT);
  }

  private static void estimate(int spread) {
    var train = groups(spread);
    var p = AnalyticalParameterCalculatorSVM.calculate(train).getSvmParameter();
    assertEquals(svm_parameter.RBF, p.kernel_type);
    assertEquals(svm_parameter.EPSILON_SVR, p.svm_type);
    assertEquals(0, p.degree);
    assertEquals(.5, p.gamma);
    assertEquals(6 + 3 * Math.sqrt((96 + 4 * spread * spread) / 5.), p.C, 1e-13);
    double tube = 3 * spread * Math.sqrt(Math.log(6) / 6);
    assertEquals(PIN ? .1 : tube, p.p, 1e-14);
    assertEquals(PIN ? tube * Math.sqrt(2. / 3) : .001, p.eps, 1e-14);
    var error = svm.svm_check_parameter(problem(train), p);
    if (PIN && spread == 0) {
      assertEquals("eps <= 0", error);
      return; // Avoid sending an invalid tolerance to the iterative solver.
    }
    assertNull(error);
    var auto = new SVMRegression();
    var fit = auto.createModel(train);
    assertEquals(p.p, auto.getParameter().getSvmParameter().p);
    assertEquals(p.eps, auto.getParameter().getSvmParameter().eps);
    // Smallest norm separates the two feasible response intervals by the minimum gap.
    double left = PIN ? 2.1 - .5 * spread : 2 - spread + tube;
    for (int i = 0; i < 6; i++) assertEquals(i < 3 ? left : 12 - left, fit.get(i, 0), FIT);
    assertEquals(left, auto.calculateYHat(new double[] {1, 0}), FIT);
    assertEquals(12 - left, auto.createModel(train).get(4, 0), FIT);
  }

  @Test
  void tubeSettings() {
    assertAll(() -> estimate(0), () -> estimate(1), () -> estimate(2));
  }
}
