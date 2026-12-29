import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.*;
import com.actelion.research.calc.regression.*;
import com.actelion.research.calc.regression.gaussianprocess.*;
import com.actelion.research.calc.regression.knn.*;
import com.actelion.research.calc.regression.linear.pls.*;
import com.actelion.research.calc.regression.linear.pls.boxcox.*;
import com.actelion.research.calc.regression.median.*;
import com.actelion.research.calc.regression.neuralnetwork.*;
import com.actelion.research.calc.regression.randomforest.*;
import com.actelion.research.calc.regression.svm.*;
import com.actelion.research.util.datamodel.ModelXYIndex;
import java.io.*;
import java.nio.file.Files;
import java.util.List;
import org.junit.jupiter.api.*;
import org.machinelearning.svm.libsvm.svm_parameter;
import smile.regression.NeuralNetwork.ActivationFunction;

class RegressionSettingsTest {
  private static final boolean PIN = true;
  private String previous;

  @BeforeEach
  void capture() {
    previous = System.getProperty("smile.threads");
  }

  @AfterEach
  void restore() {
    if (previous == null) System.clearProperty("smile.threads");
    else System.setProperty("smile.threads", previous);
  }

  @Test
  void dispatch() {
    var c = new RegressionMethodContainer();
    assertSame(c.getPLS(), c.getRegressionMethod());
    ProgressController controller =
        new ProgressController() {
          public void startProgress(String text, int min, int max) {}

          public void updateProgress(int value) {}

          public void updateProgress(int value, String message) {}

          public void stopProgress() {}

          public void showErrorMessage(String message) {
            fail(message);
          }

          public boolean threadMustDie() {
            return false;
          }
        };
    assertNull(c.getMedian().getProgressController());
    c.getMedian().setProgressController(controller);
    assertSame(controller, c.getMedian().getProgressController());
    assertNull(c.getKNN().getProgressController());
    var names =
        List.of(
            "PLS",
            "PLS Power",
            "Median",
            "KNN regression",
            "SVM regression",
            "Random Forest regression",
            "Gaussian process regression",
            "Neural network regression");
    List<ARegressionMethod<?>> methods =
        List.of(
            c.getPLS(),
            c.getPLSBoxCox(),
            c.getMedian(),
            c.getKNN(),
            c.getSVM(),
            c.getRandomForestRegression(),
            c.getGaussianProcessRegression(),
            c.getNeuralNetworkRegression());
    for (int i = 0; i < names.size(); i++) {
      var name = names.get(i);
      var model = methods.get(i);
      assertEquals(name, model.getName());
      assertSame(model, c.getRegressionMethod(" " + name + " "));
      assertSame(model, c.getRegressionMethod());
      assertSame(model.getProperties(), model.getParameter().getProperties());
      var copy = RegressionMethodContainer.createRegressionMethod(name);
      assertNotSame(model, copy);
      assertEquals(model.getClass(), copy.getClass());
      var configured = RegressionMethodContainer.createRegressionMethod(model.getParameter());
      assertSame(model.getParameter(), configured.getParameter());
      assertEquals(model.getClass(), configured.getClass());
    }
    assertThrows(
        RuntimeException.class, () -> RegressionMethodContainer.createRegressionMethod("unknown"));
    c.getKNN().getProperties().setProperty("Neighbours", "7");
    c.getKNN().decodeProperties2Parameter();
    assertEquals(7, c.getKNN().getParameter().getNeighbours());
  }

  @Test
  void responseMedians() {
    var c = new RegressionMethodContainer();
    c.setMethod("Median");
    var train = new ModelXYIndex();
    train.X = new Matrix(new double[][] {{0}, {1}, {2}, {3}});
    train.Y = new Matrix(new double[][] {{4, 5}, {25, -8}, {16, -1}, {9, 1}});
    var fit = c.createModel(train);
    assertEquals(4, fit.rows());
    for (int i = 0; i < 4; i++) assertArrayEquals(new double[] {12.5, 0}, fit.getRow(i));
    fit.set(0, 0, 100);
    c.setMethod("PLS");
    c.setMethod("Median");
    assertEquals(12.5, c.getMedian().calculateYHat(new double[] {99}));
    assertArrayEquals(new double[] {12.5, 0}, c.calculateYHat(new Matrix(1, 1)).getRow(0));
    train.X = new Matrix(3, 1);
    train.Y = new Matrix(new double[][] {{8}, {-3}, {40}});
    assertEquals(8, c.getMedian().createModel(train).get(2, 0));
    assertEquals(8, c.getMedian().calculateYHat(new Matrix(2, 1)).get(1, 0));
  }

  private static void roundTrip(ParameterRegressionMethod a, ParameterRegressionMethod b)
      throws IOException {
    b.read(a.write2String());
    assertEquals(a.getProperties(), b.getProperties());
    assertEquals(a.getName(), b.getName());
  }

  @Test
  void settings() throws Exception {
    var forest = new ParameterRandomForest();
    forest.setNumTrees(17);
    forest.setFractionMTry(.75);
    forest.setNodeSize(3);
    forest.setMaxNodes(13);
    var rf = new ParameterRandomForest();
    assertTrue(rf.compareTo(forest) > 0);
    roundTrip(forest, rf);
    assertEquals(17, rf.getNumberOfTrees());
    assertEquals(.75, rf.getFractionMTry());
    assertEquals(3, rf.getNodeSize());
    assertEquals(13, rf.getMaxNodes());
    assertEquals(0, rf.compareTo(forest));
    var gp = new ParameterGaussianProcess();
    gp.setLambda(.125);
    var gpCopy = new ParameterGaussianProcess();
    roundTrip(gp, gpCopy);
    assertEquals(.125, gpCopy.getLambda());
    var knn = new ParameterKNN(5);
    var k = new ParameterKNN(3);
    assertTrue(k.compareTo(knn) < 0);
    roundTrip(knn, k);
    assertEquals(5, k.getNeighbours());
    var median = new ParameterMedian();
    roundTrip(median, new ParameterMedian());
    assertEquals(0, median.compareTo(new ParameterMedian()));
    for (var activation : List.of(ActivationFunction.LOGISTIC_SIGMOID, ActivationFunction.TANH))
      for (int[] layers : new int[][] {{}, {12, 8, 3}}) {
        var network = new ParameterNeuralNetwork();
        network.setActivationFunction(activation);
        network.setArrInnerLayerArchitecture(layers);
        var nn = new ParameterNeuralNetwork();
        roundTrip(network, nn);
        assertArrayEquals(layers, nn.getArrInnerLayerArchitecture());
        assertEquals(activation, nn.getActivationFunction());
      }
    for (var header :
        List.of(
            ParameterMedian.getHeader(),
            ParameterNeuralNetwork.getHeader(),
            ParameterSVM.getHeader(),
            ParameterKNN.getHeader(),
            ParameterRandomForest.getHeader(),
            ParameterGaussianProcess.getHeader(),
            ParameterPLS.getHeader(),
            ParameterPLSBoxCox.getHeader()))
      assertEquals(List.of("Name", "ParameterToString"), header.subList(0, 2));
  }

  private static ParameterSVM manual() {
    var s = SVMParameterHelper.regressionEpsilonSVR();
    s.degree = 1;
    s.kernel_type = svm_parameter.LINEAR;
    s.eps = 1e-7;
    s.p = .5;
    s.C = 10;
    s.coef0 = .75;
    s.cache_size = 64;
    s.shrinking = 0;
    var p = new ParameterSVM(s);
    p.setNu(.25);
    p.setGamma(.125);
    return p;
  }

  private static void fit(ParameterSVM settings) {
    var train = new ModelXYIndex();
    train.X = new Matrix(new double[][] {{-1}, {1}});
    train.Y = new Matrix(new double[][] {{-2}, {2}});
    var svm = new SVMRegression(settings);
    var fit = svm.createModel(train);
    assertEquals(-1.5, fit.get(0, 0), 1e-12);
    assertEquals(1.5, fit.get(1, 0), 1e-12);
    assertEquals(4.5, svm.calculateYHat(new double[] {3}), 1e-12);
    assertEquals(-4.5, svm.calculateYHat(new Matrix(new double[][] {{-3}})).get(0, 0), 1e-12);
  }

  @Test
  void linearTube() {
    var p = manual();
    var copy = new ParameterSVM(p);
    assertEquals(p, copy);
    assertEquals(0, p.compareTo(copy));
    assertEquals(.25, copy.getNu());
    assertEquals(.125, copy.getGamma());
    fit(copy);
    for (int i = 0; i <= 4; i++) {
      assertEquals(i, SVMParameterHelper.getKernelType(SVMParameterHelper.getKernelType(i)));
      assertEquals(i, SVMParameterHelper.getSVMType(SVMParameterHelper.getSVMType(i)));
    }
    assertThrows(RuntimeException.class, () -> SVMParameterHelper.getKernelType("?"));
    assertThrows(RuntimeException.class, () -> SVMParameterHelper.getSVMType("?"));
  }

  @Test
  void legacy() throws Exception {
    var file = Files.createTempFile("legacy", ".properties");
    try {
      Files.writeString(file, "Name=PLS Power\nFactors=4\n");
      var old = new ParameterPLSBoxCox();
      old.setCenterData(false);
      old.read(file.toFile());
      assertEquals(4, old.getFactors());
      assertTrue(old.isCenterData());
      assertEquals(.4, old.getLambda());
      assertThrows(RuntimeException.class, () -> new ParameterPLS().read(file.toFile()));
    } finally {
      Files.deleteIfExists(file);
    }
    var p = new ParameterPLS();
    p.read("Name=PLS\nFactors=5\n");
    assertEquals(5, p.getFactors());
    assertTrue(p.isCenterData());
    var b = new ParameterPLSBoxCox();
    b.read("Name=PLS Power\nFactors=2\nLambda=0.25\n");
    assertEquals(.25, b.getLambda());
    var copy = new ParameterPLSBoxCox(b);
    assertEquals(b, copy);
    assertEquals(0, b.compareTo(copy));
    copy.setLambda(.75);
    assertNotEquals(b, copy);
    assertTrue(b.compareTo(copy) < 0);
    assertEquals(.25, b.getLambda());
    var s = new ParameterSVM();
    s.read("Name=SVM regression\nKernel=0\nSVMRegressionType=3\nEpsilon=0.01\nGamma=2\nC=4\n");
    assertEquals(-1, s.getSvmParameter().degree);
    assertEquals(.1, s.getSvmParameter().p);
    assertEquals(4, s.getSvmParameter().C);
    assertEquals(2, s.getGamma());
  }

  private static void persisted(boolean file) throws IOException {
    File path = Files.createTempFile("model", ".properties").toFile();
    try {
      var plain = new ParameterPLS(1);
      plain.setCenterData(false);
      var original = new ParameterPLSBoxCox(2);
      original.setLambda(.5);
      original.setCenterData(false);
      var svm = manual();
      var a = new ParameterPLS();
      var b = new ParameterPLSBoxCox();
      var c = new ParameterSVM();
      for (var pair :
          List.of(
              new ParameterRegressionMethod[] {plain, a},
              new ParameterRegressionMethod[] {original, b},
              new ParameterRegressionMethod[] {svm, c})) {
        if (file) {
          pair[0].write(path);
          pair[1].read(path);
        } else pair[1].read(pair[0].write2String());
      }
      assertEquals(1, a.getFactors());
      assertEquals(2, b.getFactors());
      assertEquals(PIN, a.isCenterData());
      assertEquals(PIN, b.isCenterData());
      assertEquals(PIN && file ? .4 : .5, b.getLambda());
      assertEquals(PIN && file ? "3" : "1", a.getProperties().getProperty("Factors"));
      assertEquals(PIN && file ? "3" : "2", b.getProperties().getProperty("Factors"));
      var s = c.getSvmParameter();
      assertEquals(PIN ? -1 : 1, s.degree);
      assertEquals(PIN ? .1 : .5, s.p);
      assertEquals(PIN ? .5 : .25, s.nu);
      assertEquals(PIN ? 100 : 64, s.cache_size);
      assertEquals(PIN ? 1 : 0, s.shrinking);
      assertEquals(PIN ? 0 : .75, s.coef0);
      if (!PIN) {
        assertEquals(svm, c);
        fit(c);
      }
    } finally {
      Files.deleteIfExists(path.toPath());
    }
  }

  @Test
  void persistence() {
    assertAll(() -> persisted(true), () -> persisted(false));
  }
}
