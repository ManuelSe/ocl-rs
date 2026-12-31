import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.*;
import com.actelion.research.calc.regression.gaussianprocess.ParameterGaussianProcess;
import com.actelion.research.calc.regression.linear.pls.boxcox.ParameterPLSBoxCox;
import com.actelion.research.calc.regression.median.ParameterMedian;
import com.actelion.research.calc.regression.neuralnetwork.ParameterNeuralNetwork;
import com.actelion.research.calc.regression.randomforest.ParameterRandomForest;
import com.actelion.research.calc.statistics.ModelStatisticsOverview;
import java.util.*;
import org.junit.jupiter.api.Test;
import smile.regression.NeuralNetwork.ActivationFunction;

class RegressionDisplayTest {
  @Test
  void listeners() {
    var log = new ArrayList<String>();
    record Sink(String id, List<String> events) implements ProgressListener {
      public void startProgress(String text, int min, int max) {
        events.add(id + text + min + "/" + max);
      }

      public void updateProgress(int value) {
        events.add(id + value);
      }

      public void updateProgress(int value, String msg) {
        fail(msg);
      }

      public void stopProgress() {
        events.add(id + "end");
      }

      public void showErrorMessage(String message) {
        fail(message);
      }
    }
    var dp = new DataProcessor();
    dp.setVerbose(false);
    var a = new Sink("a", log);
    var b = new Sink("b", log);
    dp.addProgressListener(a);
    dp.addProgressListener(b);
    dp.addProgressListener(a);
    dp.startProgress("fit", 2, 8);
    dp.removeProgressListener(a);
    dp.updateProgress(5);
    dp.removeProgressListener(b);
    dp.stopProgress("finished");
    dp.removeProgressListener(a);
    dp.updateProgress(8);
    assertEquals(List.of("afit2/8", "bfit2/8", "afit2/8", "b5", "a5", "aend"), log);
    assertFalse(dp.threadMustDie());
    dp.setThreadMaster(() -> true);
    assertTrue(dp.threadMustDie());
    dp.setThreadMaster(null);
    assertFalse(dp.threadMustDie());
  }

  @Test
  void decimalFormats() {
    var gp = new ParameterGaussianProcess();
    gp.setLambda(.0625);
    var power = new ParameterPLSBoxCox(3);
    power.setLambda(.0625);
    var category = Locale.Category.FORMAT;
    var old = Locale.getDefault(category);
    try {
      for (var locale : List.of(Locale.US, Locale.GERMANY, Locale.US)) {
        Locale.setDefault(category, locale);
        assertEquals("ParameterGaussianProcess{lambda=0.063}", gp.toString());
        String decimal = locale.equals(Locale.US) ? "0.062" : "0,062";
        assertEquals(
            "ParameterPLSBoxCox{name=PLS Power, factors=3, lambda=" + decimal + "}",
            power.toString());
        assertEquals(.0625, gp.getLambda(), 0);
        assertEquals(.0625, power.getLambda(), 0);
      }
    } finally {
      Locale.setDefault(category, old);
    }
  }

  @Test
  void fields() {
    var net = new ParameterNeuralNetwork();
    net.setArrInnerLayerArchitecture(new int[] {7, 2});
    net.setActivationFunction(ActivationFunction.TANH);
    assertEquals(
        "ParameterNeuralNetwork{arrInnerLayerArchitecture=[7, 2], activationFunction=Tangens}",
        net.toString());
    net.setActivationFunction(ActivationFunction.LOGISTIC_SIGMOID);
    assertEquals(
        "ParameterNeuralNetwork{arrInnerLayerArchitecture=[7, 2],"
            + " activationFunction=LogisticSigmoid}",
        net.toString());
    var rf = new ParameterRandomForest();
    rf.setNumTrees(17);
    rf.setFractionMTry(.25);
    rf.setNodeSize(4);
    rf.setMaxNodes(29);
    assertEquals(
        "ParameterRNDForest{name=Random Forest regression trees=17 frac variables=0.25 nodeSize=4"
            + " maxNodes=29}",
        rf.toString());
    assertEquals("ParameterMedian{name=Median}", new ParameterMedian().toString());
    var stats = new ModelStatisticsOverview(-2, .5, 3, 2.5);
    assertEquals("ModelStatisticsOverview{min=-2.0, avr=0.5, max=3.0, sdv=2.5}", stats.toString());
  }
}
