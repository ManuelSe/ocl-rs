import static org.junit.jupiter.api.Assertions.*;
import static smile.regression.NeuralNetwork.ActivationFunction.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.regression.neuralnetwork.*;
import com.actelion.research.util.datamodel.ModelXYIndex;
import java.util.*;
import org.junit.jupiter.api.Test;
import smile.regression.*;
import smile.regression.NeuralNetwork.ActivationFunction;

class NeuralLearningTest {
  private static void row(NeuralNetwork net, int layer, int index, double... weights) {
    var target = net.getWeight(layer)[index];
    assertEquals(weights.length, target.length);
    System.arraycopy(weights, 0, target, 0, weights.length);
  }

  private static double activation(ActivationFunction f, double x) {
    return f == TANH ? Math.tanh(x) : 1 / (1 + Math.exp(-x));
  }

  @Test
  void forward() {
    for (var f : List.of(TANH, LOGISTIC_SIGMOID)) {
      var net = new NeuralNetwork(f, 2, 2, 1);
      assertNull(net.getWeight(0));
      row(net, 1, 0, .5, -1, .25);
      row(net, 1, 1, -.5, .5, -.125);
      row(net, 2, 0, 2, -3, .25);
      double[][] x = {{0, 0}, {1, -2}, {2, 1}, {-3, 4}};
      double[] values = new double[x.length];
      for (int i = 0; i < x.length; i++) {
        double a = x[i][0], b = x[i][1];
        values[i] =
            2 * activation(f, .5 * a - b + .25) - 3 * activation(f, -.5 * a + .5 * b - .125) + .25;
        assertEquals(values[i], net.predict(x[i]), 2e-15);
      }
      Regression<double[]> copied = net.clone();
      assertArrayEquals(values, copied.predict(x), 2e-15);
      net.getWeight(2)[0][2] += 2;
      assertArrayEquals(values, copied.predict(x), 2e-15);
      assertThrows(IllegalArgumentException.class, () -> net.predict(new double[] {1}));
    }
  }

  @Test
  void chainRule() {
    for (var f : List.of(TANH, LOGISTIC_SIGMOID)) {
      var net = new NeuralNetwork(f, 0., 0., 1, 2, 1);
      net.setLearningRate(.125);
      row(net, 1, 0, 1, -2);
      row(net, 1, 1, .5, -1);
      row(net, 2, 0, 2, -1, 1.5);
      double h = f == TANH ? 0 : .5;
      double derivative = f == TANH ? 1 : .25;
      double[] x = {2};
      double prediction = 1.5 + h;
      assertEquals(prediction, net.predict(x));
      assertEquals(1, net.learn(x, prediction + 1, 2));
      assertArrayEquals(new double[] {2 + .25 * h, -1 + .25 * h, 1.75}, net.getWeight(2)[0]);
      assertArrayEquals(new double[] {1 + derivative, -2 + .5 * derivative}, net.getWeight(1)[0]);
      assertArrayEquals(
          new double[] {.5 - .5 * derivative, -1 - .25 * derivative}, net.getWeight(1)[1]);
    }
  }

  // Independent scalar loss for two hidden layers and a linear readout.
  private static double loss(ActivationFunction f, double[] w) {
    double h0 = activation(f, .5 * w[0] - w[1] + w[2]);
    double h1 = activation(f, .5 * w[3] - w[4] + w[5]);
    double g0 = activation(f, h0 * w[6] + h1 * w[7] + w[8]);
    double g1 = activation(f, h0 * w[9] + h1 * w[10] + w[11]);
    double error = .75 - (g0 * w[12] + g1 * w[13] + w[14]);
    return .5 * error * error;
  }

  private static double gradient(ActivationFunction f, double[] w, int i, double h) {
    var up = w.clone();
    var down = w.clone();
    up[i] += h;
    down[i] -= h;
    return (loss(f, up) - loss(f, down)) / (2 * h);
  }

  @Test
  void numericalGradient() {
    for (var f : List.of(TANH, LOGISTIC_SIGMOID)) {
      var net = new NeuralNetwork(f, 0., 0., 2, 2, 2, 1);
      net.setLearningRate(.25);
      double[] w = {
        .5, -.25, .125, -.5, .25, -.375, .75, .125, .25, -.25, .5, .375, .75, -.5, .125
      };
      int k = 0;
      for (int layer = 1; layer <= 3; layer++)
        for (var target : net.getWeight(layer))
          for (int i = 0; i < target.length; i++) target[i] = w[k++];
      assertEquals(loss(f, w), net.learn(new double[] {.5, -1}, .75, 1), 2e-15);
      k = 0;
      for (int layer = 1; layer <= 3; layer++)
        for (var target : net.getWeight(layer))
          for (double v : target) {
            double expected = gradient(f, w, k, 0x1.0p-17);
            assertEquals(expected, gradient(f, w, k, 0x1.0p-18), 2e-9);
            assertEquals(expected, (w[k] - v) * 4, 2e-9);
            k++;
          }
      assertEquals(15, k);
    }
  }

  @Test
  void epochs() {
    for (var trainer :
        List.of(new NeuralNetwork.Trainer(1, 1), new NeuralNetwork.Trainer(TANH, 1, 1))) {
      assertSame(
          trainer, trainer.setNumEpochs(1).setLearningRate(1).setMomentum(0).setWeightDecay(0));
      // A sole zero input, unit learning rate and no momentum overwrite any initial bias.
      var net = trainer.train(new double[][] {{0}}, new double[] {3});
      assertEquals(3, net.predict(new double[] {0}), 5e-16);
      assertEquals(1, net.getLearningRate());
      assertEquals(0, net.getMomentum());
      assertEquals(0, net.getWeightDecay());
      net.setLearningRate(.5);
      net.learn(new double[][] {{0}, {0}}, new double[] {-1, -1});
      assertEquals(0, net.predict(new double[] {0}), 5e-16);
    }
  }

  @Test
  void settings() {
    var n = new NeuralNetwork(1, 1);
    // Record the constructor's historical settings separately from trainer defaults.
    assertEquals(.1, n.getLearningRate());
    assertEquals(.0001, n.getMomentum());
    assertEquals(.9, n.getWeightDecay());
    n.setWeightDecay(.1);
    n.setMomentum(.25);
    n.setLearningRate(.5);
    var trainer = new NeuralNetwork.Trainer(1, 1);
    assertThrows(IllegalArgumentException.class, () -> new NeuralNetwork(1));
    assertThrows(IllegalArgumentException.class, () -> new NeuralNetwork.Trainer(1, 2));
    assertThrows(IllegalArgumentException.class, () -> new NeuralNetwork(1, 0, 1));
    assertThrows(IllegalArgumentException.class, () -> trainer.setNumEpochs(0));
    assertThrows(IllegalArgumentException.class, () -> trainer.setLearningRate(0));
    assertThrows(IllegalArgumentException.class, () -> trainer.setMomentum(1));
    assertThrows(IllegalArgumentException.class, () -> trainer.setWeightDecay(-.1));
    assertThrows(IllegalArgumentException.class, () -> n.setMomentum(1));
    assertThrows(IllegalArgumentException.class, () -> n.setWeightDecay(.11));
    assertThrows(IllegalArgumentException.class, () -> n.setLearningRate(0));
    assertEquals(.25, n.getMomentum());
    assertEquals(.1, n.getWeightDecay());
    assertEquals(.5, n.getLearningRate());
  }

  @Test
  void wrapper() {
    var train = new ModelXYIndex();
    train.X = new Matrix(new double[][] {{-1}, {0}, {1}});
    train.Y = new Matrix(new double[][] {{-2}, {0}, {2}});
    for (var f : List.of(TANH, LOGISTIC_SIGMOID)) {
      var options = new ParameterNeuralNetwork();
      options.setActivationFunction(f);
      var model = new NeuralNetworkRegression(options);
      assertEquals(0, model.compareTo(new NeuralNetworkRegression(options)));
      for (int[] shape : new int[][] {{}, {2}}) {
        options.setArrInnerLayerArchitecture(shape);
        var fit = model.createModel(train);
        assertEquals(3, fit.rows());
        assertEquals(1, fit.cols());
        var repeat = model.calculateYHat(train.X);
        for (int i = 0; i < 3; i++) {
          assertTrue(Double.isFinite(fit.get(i, 0)));
          assertEquals(fit.get(i, 0), repeat.get(i, 0));
          assertEquals(fit.get(i, 0), model.calculateYHat(new double[] {i - 1}));
        }
        if (shape.length == 0)
          assertEquals(2 * fit.get(1, 0), fit.get(0, 0) + fit.get(2, 0), 2e-15);
      }
    }
  }
}
