import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.regression.svm.*;
import com.actelion.research.util.datamodel.ModelXYIndex;
import org.junit.jupiter.api.Test;
import org.machinelearning.svm.libsvm.svm_parameter;

class SvmNuConstructorTest {
  private static final boolean PIN = true;

  @Test
  void constructor() {
    for (double nu : new double[] {.1, .25, .5, 1}) {
      if (PIN) {
        RuntimeException e = assertThrows(RuntimeException.class, () -> new ParameterSVM(nu));
        assertEquals("Only Epsilon support vector regression possible!", e.getMessage());
      } else {
        var p = new ParameterSVM(nu);
        var explicit = new ParameterSVM();
        explicit.setNu(nu);
        assertTrue(p.equals(explicit));
        assertEquals(explicit.getProperties(), p.getProperties());
        assertEquals(svm_parameter.EPSILON_SVR, p.getSvmParameter().svm_type);
        assertEquals(nu, p.getSvmParameter().nu);
        assertEquals(nu, p.getNu());
      }
    }
  }

  @Test
  void controls() {
    assertEquals(svm_parameter.C_SVC, SVMParameterHelper.standard().svm_type);
    assertThrows(RuntimeException.class, () -> new ParameterSVM(SVMParameterHelper.standard()));
    assertThrows(
        RuntimeException.class, () -> new ParameterSVM(SVMParameterHelper.regressionNuSVR(.25)));
    var d = new ModelXYIndex();
    d.X = new Matrix(new double[][] {{-1}, {1}});
    d.Y = new Matrix(new double[][] {{-2}, {2}});
    for (double nu : new double[] {.25, .75}) {
      var raw = SVMParameterHelper.regressionEpsilonSVR();
      raw.degree = 1;
      raw.C = 10;
      raw.kernel_type = svm_parameter.LINEAR;
      raw.p = .5;
      raw.eps = 1e-7;
      var p = new ParameterSVM(raw);
      var model = new SVMRegression(p);
      model.setNu(nu);
      var fit = model.createModel(d);
      assertSame(p, model.getParameter());
      assertEquals(nu, p.getNu());
      assertEquals(Double.toString(nu), p.getProperties().getProperty("Nu"));
      assertEquals(-1.5, fit.get(0, 0), 1e-12);
      assertEquals(1.5, fit.get(1, 0), 1e-12);
      assertEquals(4.5, model.calculateYHat(new double[] {3}), 1e-12);
    }
  }
}
