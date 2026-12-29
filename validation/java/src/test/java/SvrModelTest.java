import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.regression.svm.SVMParameterHelper;
import com.actelion.research.calc.regression.svm.svm;
import java.io.*;
import java.nio.file.Files;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.machinelearning.svm.libsvm.*;

class SvrModelTest {
  static svm_node node(int id, double value) {
    var n = new svm_node();
    n.index = id;
    n.value = value;
    return n;
  }

  static svm_node[] point(double x) {
    return new svm_node[] {node(3, x)};
  }

  static svm_problem problem(double... labels) {
    var d = new svm_problem();
    d.l = labels.length;
    d.y = labels;
    d.x = new svm_node[d.l][];
    for (int i = 0; i < d.l; i++) d.x[i] = point(1);
    return d;
  }

  static svm_parameter linear() {
    var p = SVMParameterHelper.regressionEpsilonSVR();
    p.degree = 1;
    p.kernel_type = svm_parameter.LINEAR;
    p.eps = 1e-8;
    p.p = 0;
    p.C = 2;
    return p;
  }

  @Test
  void nu() {
    var d = problem(1, 5);
    d.x[0] = point(-1);
    for (double nu : new double[] {.125, .25, .5, .75, 1}) {
      var p = SVMParameterHelper.regressionNuSVR(nu);
      p.kernel_type = svm_parameter.LINEAR;
      p.eps = 1e-8;
      p.C = 2;
      assertNull(svm.svm_check_parameter(d, p));
      double a = Math.min(1, 2 * nu);
      for (var m :
          List.of(svm.svm_train(d, p, null), org.machinelearning.svm.libsvm.svm.svm_train(d, p))) {
        assertEquals(svm_parameter.NU_SVR, svm.svm_get_svm_type(m));
        assertEquals(2, svm.svm_get_nr_class(m));
        assertEquals(2, svm.svm_get_nr_sv(m));
        assertEquals(0, svm.svm_check_probability_model(m));
        int[] indices = new int[2];
        svm.svm_get_sv_indices(m, indices);
        assertArrayEquals(new int[] {1, 2}, indices);
        int[] labels = {8, 9};
        svm.svm_get_labels(m, labels);
        assertArrayEquals(new int[] {8, 9}, labels);
        assertArrayEquals(new double[] {-a, a}, m.sv_coef[0]);
        assertEquals(-3, m.rho[0]);
        for (int j = -4; j <= 4; j++) {
          double[] decision = {Double.NaN};
          double expected = 3 + a * j;
          assertEquals(expected, svm.svm_predict_values(m, point(j * .5), decision));
          assertEquals(expected, decision[0]);
          assertEquals(expected, org.machinelearning.svm.libsvm.svm.svm_predict(m, point(j * .5)));
        }
      }
    }
    for (double invalid : new double[] {0, -1, 1.01})
      assertNotNull(svm.svm_check_parameter(d, SVMParameterHelper.regressionNuSVR(invalid)));
  }

  @Test
  void calibration() throws Exception {
    var d = problem(-2, -1, 0, 1, 2);
    var p = linear();
    double[] a = new double[5], b = new double[5];
    svm.svm_cross_validation(d, p, 5, a);
    org.machinelearning.svm.libsvm.svm.svm_cross_validation(d, p, 5, b);
    // With four training labels the center of the median interval is used.
    assertArrayEquals(new double[] {.5, .5, 0, -.5, -.5}, a);
    assertArrayEquals(a, b);
    p.probability = 1;
    var path = Files.createTempFile("laplace", ".model");
    try {
      var direct = svm.svm_train(d, p, null);
      var bundled = org.machinelearning.svm.libsvm.svm.svm_train(d, p);
      org.machinelearning.svm.libsvm.svm.svm_save_model(path.toString(), bundled);
      var reloaded = svm.svm_load_model(path.toString());
      for (var m : List.of(direct, bundled, reloaded)) {
        assertEquals(1, svm.svm_check_probability_model(m));
        assertEquals(1.6, svm.svm_get_svr_probability(m));
        assertEquals(1.6, org.machinelearning.svm.libsvm.svm.svm_get_svr_probability(m));
        double[] untouched = {77, 88};
        assertEquals(0, svm.svm_predict_probability(m, point(1), untouched));
        assertArrayEquals(new double[] {77, 88}, untouched);
      }
    } finally {
      Files.deleteIfExists(path);
    }
  }

  @Test
  void precomputed() throws Exception {
    var d = problem(-2, 2);
    d.x[0] = new svm_node[] {node(0, 1), node(1, 1), node(2, 0)};
    d.x[1] = new svm_node[] {node(0, 2), node(1, 0), node(2, 1)};
    var p = linear();
    p.kernel_type = svm_parameter.PRECOMPUTED;
    p.p = .5;
    var modelFit = svm.svm_train(d, p, null);
    assertArrayEquals(new double[] {-1.5, 1.5}, modelFit.sv_coef[0]);
    var path = Files.createTempFile("kernel", ".model");
    try {
      svm.svm_save_model(path.toString(), modelFit);
      var loaded =
          org.machinelearning.svm.libsvm.svm.svm_load_model(
              new BufferedReader(new StringReader(Files.readString(path))));
      assertEquals(1, loaded.SV[1].length);
      assertEquals(2, loaded.SV[1][0].value);
      int[] ids = {-1, -1};
      svm.svm_get_sv_indices(loaded, ids);
      assertArrayEquals(new int[] {-1, -1}, ids);
      for (var model : List.of(modelFit, loaded)) {
        for (int i = 0; i <= 8; i++) {
          double a = i / 8.;
          svm_node[] query = {node(0, 0), node(1, a), node(2, 1 - a)};
          assertEquals(1.5 * (1 - 2 * a), svm.svm_predict(model, query));
          assertEquals(
              1.5 * (1 - 2 * a), org.machinelearning.svm.libsvm.svm.svm_predict(model, query));
        }
      }
    } finally {
      Files.deleteIfExists(path);
    }
  }

  private static svm_model copy(svm_model m) throws Exception {
    var buf = new ByteArrayOutputStream();
    try (var out = new ObjectOutputStream(buf)) {
      out.writeObject(m);
    }
    try (var in = new ObjectInputStream(new ByteArrayInputStream(buf.toByteArray()))) {
      return (svm_model) in.readObject();
    }
  }

  @Test
  void sparseKernels() throws Exception {
    for (String kernel : List.of("linear", "polynomial", "sigmoid", "rbf")) {
      String header = "svm_type epsilon_svr\nkernel_type " + kernel + "\n";
      if (kernel.equals("polynomial")) header += "degree 3\n";
      if (!kernel.equals("linear")) header += "gamma 0.25\n";
      if (kernel.equals("sigmoid") || kernel.equals("polynomial")) header += "coef0 1\n";
      String payload =
          header + "nr_class 2\ntotal_sv 2\nrho 0.75\nSV\n0.5 3:2 7:1\n-0.5 1:-1 3:1\n";
      var m = svm.svm_load_model(new BufferedReader(new StringReader(payload)));
      for (var model : List.of(m, copy(m))) {
        for (double x : new double[] {-2, -.5, 0, .5, 2}) {
          // Query has no coordinate 1 or 7. Feature 9 is absent in both support vectors.
          svm_node[] q = {node(3, x), node(9, 2)};
          double expected =
              switch (kernel) {
                case "linear" -> x / 2;
                case "polynomial" -> (Math.pow(1 + x / 2, 3) - Math.pow(1 + x / 4, 3)) / 2;
                case "sigmoid" -> (Math.tanh(1 + x / 2) - Math.tanh(1 + x / 4)) / 2;
                default ->
                    (Math.exp(-.25 * ((x - 2) * (x - 2) + 5))
                            - Math.exp(-.25 * ((x - 1) * (x - 1) + 5)))
                        / 2;
              };
          assertEquals(expected - .75, svm.svm_predict(model, q), 2e-15);
          assertEquals(
              expected - .75, org.machinelearning.svm.libsvm.svm.svm_predict(model, q), 2e-15);
        }
      }
    }
  }

  @Test
  void reporters() {
    var d = problem(-1, 1);
    d.x[0] = point(-1);
    var local = new StringBuilder();
    var base = new StringBuilder();
    try {
      svm.svm_set_print_string_function(local::append);
      org.machinelearning.svm.libsvm.svm.svm_set_print_string_function(base::append);
      svm.svm_train(d, linear(), null);
      assertTrue(local.toString().contains("nSV = 2"));
      assertTrue(base.isEmpty());
      org.machinelearning.svm.libsvm.svm.svm_train(d, linear());
      assertEquals(local.toString(), base.toString());
    } finally {
      svm.svm_set_print_string_function(null);
      org.machinelearning.svm.libsvm.svm.svm_set_print_string_function(null);
    }
  }
}
