import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.regression.*;
import com.actelion.research.calc.regression.gaussianprocess.*;
import com.actelion.research.calc.regression.linear.pls.*;
import com.actelion.research.calc.regression.linear.pls.boxcox.*;
import com.actelion.research.calc.regression.median.*;
import com.actelion.research.calc.regression.neuralnetwork.*;
import com.actelion.research.calc.regression.randomforest.*;
import com.actelion.research.calc.regression.svm.*;
import com.actelion.research.util.datamodel.ModelXYIndex;
import java.io.*;
import java.nio.file.Files;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.machinelearning.svm.libsvm.svm_parameter;
import smile.regression.NeuralNetwork.ActivationFunction;

class RegressionParameterTest {
  // A name-only configuration exposes the abstract base without inheriting a model's fields.
  private static final class Named extends ParameterRegressionMethod {
    Named() {
      super();
    }

    Named(String name) {
      super(name);
    }

    Named(ParameterRegressionMethod source) {
      super(source);
    }

    @Override
    protected void decodeProperties2Parameter() {}

    @Override
    public int compareTo(ParameterRegressionMethod other) {
      return getName().compareTo(other.getName());
    }
  }

  @Test
  void namesAndHeaders() throws IOException {
    var blank = new Named();
    assertNull(blank.getName());
    assertTrue(blank.getProperties().isEmpty());
    String name = "  dose=low:\\trial\tα\n#2";
    var original = new Named(name);
    var copy = new Named(original);
    assertNotSame(original.getProperties(), copy.getProperties());
    assertTrue(original.equals(copy));
    assertEquals(name, copy.getProperties().getProperty("Name"));
    blank.read(original.write2String());
    assertEquals(name, blank.getName());
    copy.setName("Dose");
    assertFalse(original.equals(copy));
    assertEquals(name, original.getName());
    blank.copy(copy);
    assertEquals("Dose", blank.getName());
    var header = ParameterRegressionMethod.getHeader();
    assertEquals(List.of("Name", "ParameterToString"), header);
    header.clear();
    assertEquals(List.of("Name", "ParameterToString"), ParameterRegressionMethod.getHeader());
  }

  @Test
  void constructorsAndRebinding() {
    String previous = System.getProperty("smile.threads");
    try {
      var median = new MedianRegression();
      assertEquals("Median", median.getName());
      var forest = new RandomForestRegression().getParameter();
      assertEquals(100, forest.getNumberOfTrees());
      assertEquals(.333, forest.getFractionMTry());
      assertEquals(5, forest.getNodeSize());
      assertEquals(50, forest.getMaxNodes());
      var network = new NeuralNetworkRegression().getParameter();
      assertSame(ActivationFunction.LOGISTIC_SIGMOID, network.getActivationFunction());
      assertArrayEquals(new int[0], network.getArrInnerLayerArchitecture());
      var model = new GaussianProcessRegression();
      var old = model.getParameter();
      assertEquals(.005, old.getLambda());
      var replacement = new ParameterGaussianProcess();
      replacement.setLambda(.25);
      model.setParameterRegressionMethod(replacement);
      model.setLambda(.0625);
      assertSame(replacement, model.getParameter());
      assertEquals(.0625, replacement.getLambda());
      assertEquals(.005, old.getLambda());
      assertEquals("0.0625", model.getProperties().getProperty("Lambda"));
      model.getProperties().setProperty("Lambda", "1.25e-1");
      model.decodeProperties2Parameter();
      assertEquals(.125, replacement.getLambda());
      var same = new ParameterGaussianProcess();
      same.setLambda(.125);
      assertEquals(0, replacement.compareTo(same));
      assertEquals(0, same.compareTo(replacement));
    } finally {
      if (previous == null) System.clearProperty("smile.threads");
      else System.setProperty("smile.threads", previous);
    }
  }

  @Test
  void plainFactors() throws IOException {
    var file = Files.createTempFile("pls-factors", ".properties");
    try {
      var decoded = new ParameterPLS();
      assertEquals(3, decoded.getFactors());
      for (int factors : new int[] {1, 5, 17}) {
        var original = new ParameterPLS(factors);
        original.write(file.toFile());
        var stored = new Properties();
        try (var reader = Files.newBufferedReader(file)) {
          stored.load(reader);
        }
        assertEquals("PLS", stored.getProperty("Name"));
        assertEquals(Integer.toString(factors), stored.getProperty("Factors"));
        decoded.read(file.toFile());
        assertTrue(original.equals(decoded));
        assertEquals(factors, decoded.getFactors());
        assertTrue(decoded.isCenterData());
        decoded.setFactors(factors + 1);
        assertFalse(original.equals(decoded));
        assertTrue(original.compareTo(decoded) < 0);
        assertTrue(decoded.compareTo(original) > 0);
      }
      assertFalse(decoded.equals(null));
      assertFalse(decoded.equals(new ParameterGaussianProcess()));
      assertThrows(NumberFormatException.class, () -> decoded.read("Name=PLS\nFactors=one\n"));
    } finally {
      Files.deleteIfExists(file);
    }
  }

  @Test
  void powerCopyAndOrder() throws IOException {
    var source = new ParameterPLSBoxCox();
    source.setFactors(7);
    source.setCenterData(false);
    var target = new ParameterPLSBoxCox();
    for (double lambda : new double[] {-.5, 0, .25, 2}) {
      source.setLambda(lambda);
      target.copy(source);
      assertTrue(target.equals(source));
      assertEquals(0, target.compareTo(source));
      assertFalse(target.isCenterData());
      assertEquals(7, target.getFactors());
      assertEquals(lambda, target.getLambda());
      assertEquals(Double.toString(lambda), target.getProperties().getProperty("Lambda"));
      assertNotSame(target.getProperties(), source.getProperties());
      target.setLambda(lambda + .125);
      assertFalse(target.equals(source));
      assertTrue(target.compareTo(source) > 0);
      target.setFactors(6);
      assertTrue(target.compareTo(source) < 0);
      assertEquals(lambda, source.getLambda());
      assertEquals(7, source.getFactors());
    }
    assertFalse(target.equals(new ParameterPLS(6)));
    target.read("Name=PLS Power\nFactors=2\nLambda=-0.125\n");
    assertEquals(2, target.getFactors());
    assertEquals(-.125, target.getLambda());
  }

  @Test
  void transformedBatch() {
    // y=(x+1)^2 and lambda=1/2 give a single latent relation 2*x.
    var train = new ModelXYIndex();
    train.X = new Matrix(new double[][] {{1}, {2}, {3}, {4}});
    train.Y = new Matrix(new double[][] {{4}, {9}, {16}, {25}});
    var model = new PLSBoxCoxY();
    model.setFactors(1);
    model.setLambda(.5);
    model.createModel(train);
    Matrix input = new Matrix(new double[][] {{5}, {1.5}, {2}, {5}});
    Matrix out = model.calculateYHat(input);
    assertEquals(4, out.rows());
    assertEquals(1, out.cols());
    double[] exact = {36, 6.25, 9, 36};
    for (int i = 0; i < exact.length; i++) {
      assertEquals(exact[i], out.get(i, 0), 1e-12);
      assertEquals(exact[i], model.calculateYHat(input.getRow(i)), 1e-12);
    }
    assertEquals(5, input.get(0, 0));
    assertEquals(4, train.Y.get(0, 0));
  }

  @Test
  void networkEncoding() throws IOException {
    var settings = new ParameterNeuralNetwork();
    for (var entry :
        Map.of(
                "Tangens",
                ActivationFunction.TANH,
                "LogisticSigmoid",
                ActivationFunction.LOGISTIC_SIGMOID)
            .entrySet()) {
      String label = entry.getKey();
      var activation = entry.getValue();
      assertEquals(label, NeuralNetworkParameterHelper.getActivationFunctionName(activation));
      assertSame(activation, NeuralNetworkParameterHelper.getActivationFunction(label));
      settings.getProperties().setProperty("ActivationFunction", label);
      settings.getProperties().setProperty("InnerLayerArchitecture", "[3,12,3]");
      settings.decodeProperties2Parameter();
      assertSame(activation, settings.getActivationFunction());
      assertArrayEquals(new int[] {3, 12, 3}, settings.getArrInnerLayerArchitecture());
      var equivalent = new ParameterNeuralNetwork();
      equivalent.setActivationFunction(activation);
      equivalent.setArrInnerLayerArchitecture(new int[] {3, 12, 3});
      assertEquals("[3,12,3]", equivalent.getProperties().getProperty("InnerLayerArchitecture"));
      assertEquals(0, settings.compareTo(equivalent));
      var saved = equivalent.write2String();
      equivalent.setArrInnerLayerArchitecture(new int[] {11});
      settings.read(saved);
      assertArrayEquals(new int[] {3, 12, 3}, settings.getArrInnerLayerArchitecture());
    }
    for (String invalid : new String[] {"TANH", "tangens", "", null})
      assertThrows(
          RuntimeException.class,
          () -> NeuralNetworkParameterHelper.getActivationFunction(invalid));
  }

  @Test
  void manualSvr() throws IOException {
    var source = new ParameterSVM();
    source.setSVMRegressionType(svm_parameter.EPSILON_SVR);
    source.setC(4.5);
    source.setEpsilon(.003);
    source.setKernelType(svm_parameter.LINEAR);
    source.setGamma(.25);
    assertThrows(RuntimeException.class, () -> source.setSVMRegressionType(svm_parameter.NU_SVR));
    var raw = source.getSvmParameter();
    assertEquals(svm_parameter.EPSILON_SVR, raw.svm_type);
    assertEquals(4.5, raw.C);
    assertEquals(.003, raw.eps);
    assertEquals(.1, raw.p);
    assertEquals(svm_parameter.LINEAR, raw.kernel_type);
    assertEquals(.25, raw.gamma);
    raw.C = -1;
    assertEquals(4.5, source.getSvmParameter().C);
    var copy = new ParameterSVM();
    copy.read(source.write2String());
    assertTrue(source.equals(copy));
    assertEquals(0, source.compareTo(copy));
    copy.setC(9);
    assertFalse(source.equals(copy));
    assertTrue(source.compareTo(copy) < 0);
    copy.setC(4.5);
    copy.setEpsilon(.001);
    assertFalse(source.equals(copy));
    assertTrue(source.compareTo(copy) > 0);
  }

  @Test
  void javaSerialization() throws IOException, ClassNotFoundException {
    var gp = new ParameterGaussianProcess();
    gp.setLambda(.03125);
    var power = new ParameterPLSBoxCox(6);
    power.setCenterData(false);
    power.setLambda(.25);
    var net = new ParameterNeuralNetwork();
    net.setArrInnerLayerArchitecture(new int[] {9, 4});
    net.setActivationFunction(ActivationFunction.TANH);
    var svm = new ParameterSVM();
    svm.setNu(.75);
    var bytes = new ByteArrayOutputStream();
    try (var writer = new ObjectOutputStream(bytes)) {
      writer.writeObject(gp);
      writer.writeObject(power);
      writer.writeObject(net);
      writer.writeObject(svm);
    }
    gp.setLambda(1);
    power.setLambda(1);
    net.getArrInnerLayerArchitecture()[0] = 7;
    svm.setNu(.5);
    try (var reader = new ObjectInputStream(new ByteArrayInputStream(bytes.toByteArray()))) {
      assertEquals(.03125, ((ParameterGaussianProcess) reader.readObject()).getLambda());
      var p = (ParameterPLSBoxCox) reader.readObject();
      assertEquals(.25, p.getLambda());
      assertEquals(6, p.getFactors());
      assertFalse(p.isCenterData());
      var n = (ParameterNeuralNetwork) reader.readObject();
      assertSame(ActivationFunction.TANH, n.getActivationFunction());
      assertArrayEquals(new int[] {9, 4}, n.getArrInnerLayerArchitecture());
      var s = (ParameterSVM) reader.readObject();
      assertEquals(.75, s.getNu());
      assertEquals(.75, s.getSvmParameter().nu);
    }
  }
}
