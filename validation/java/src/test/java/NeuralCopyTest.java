import static org.junit.jupiter.api.Assertions.*;

import java.io.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import smile.regression.*;

class NeuralCopyTest {
  private static final boolean PIN = true;

  private static NeuralNetwork line() {
    var net = new NeuralNetwork(NeuralNetwork.ActivationFunction.TANH, .5, .0625, 2, 1);
    net.setLearningRate(.125);
    var row = net.getWeight(1)[0];
    row[0] = 1;
    row[1] = -2;
    row[2] = .5;
    return net;
  }

  private static byte[] save(NeuralNetwork model) throws IOException {
    var out = new ByteArrayOutputStream();
    try (var writer = new ObjectOutputStream(out)) {
      writer.writeObject(model);
    }
    return out.toByteArray();
  }

  private static NeuralNetwork load(byte[] data) throws Exception {
    try (var reader = new ObjectInputStream(new ByteArrayInputStream(data))) {
      return (NeuralNetwork) reader.readObject();
    }
  }

  @Test
  void continuation() throws Exception {
    var original = line();
    double[] x = {2, 1};
    assertEquals(.5, original.predict(x));
    assertEquals(1, original.learn(x, 1.5, 2));
    double shrink = 127. / 128;
    double[] first = {1.25 * shrink, -1.875 * shrink, .625};
    assertArrayEquals(first, original.getWeight(1)[0]);
    var clone = original.clone();
    var restored = load(save(clone));
    double predicted = 2 * first[0] + first[1] + first[2];
    for (var model : List.of(clone, restored)) {
      assertNotSame(original.getWeight(1), model.getWeight(1));
      assertNotSame(original.getWeight(1)[0], model.getWeight(1)[0]);
      assertEquals(.125, model.getLearningRate());
      assertEquals(.5, model.getMomentum());
      assertEquals(.0625, model.getWeightDecay());
      assertEquals(predicted, model.predict(x));
      // Zero residual isolates the saved half-momentum step. Bias is not shrunk.
      OnlineRegression<double[]> online = model;
      online.learn(x, predicted);
      assertArrayEquals(
          new double[] {(first[0] + .125) * shrink, (first[1] + .0625) * shrink, .6875},
          model.getWeight(1)[0]);
      assertArrayEquals(first, original.getWeight(1)[0]);
    }
    clone.setMomentum(0);
    assertEquals(.5, restored.getMomentum());
    assertEquals(.5, original.getMomentum());
    assertArrayEquals(new double[] {2, 1}, x);
  }

  private static final class Audit extends ObjectOutputStream {
    final Set<NeuralNetwork> networks = Collections.newSetFromMap(new IdentityHashMap<>());

    Audit() throws IOException {
      super(OutputStream.nullOutputStream());
      enableReplaceObject(true);
    }

    @Override
    protected Object replaceObject(Object o) {
      if (o instanceof NeuralNetwork n) networks.add(n);
      return o;
    }
  }

  @Test
  void ownership() throws Exception {
    var source = line();
    var copy = source.clone();
    byte[] before = save(copy);
    source.predict(new double[] {5, 7});
    assertEquals(PIN, !Arrays.equals(before, save(copy)));
    for (int depth = 1; depth <= 4; depth++) {
      try (var audit = new Audit()) {
        audit.writeObject(copy);
        assertTrue(audit.networks.contains(copy));
        assertEquals(PIN, audit.networks.contains(source));
        assertEquals(PIN ? depth + 1 : 1, audit.networks.size());
      }
      copy = copy.clone();
    }
    source.learn(new double[] {2, 1}, 10);
    assertEquals(.5, copy.predict(new double[] {2, 1}));
    assertEquals(.5, load(save(copy)).predict(new double[] {2, 1}));
  }
}
