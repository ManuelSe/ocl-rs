import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.docking.LigandPose;
import com.actelion.research.chem.docking.scoring.AbstractScoringEngine;
import java.util.*;
import org.junit.jupiter.api.Test;

class PoseDihedralTest {
  // docking-007
  private static final boolean PIN = true;

  private static final class Linear extends AbstractScoringEngine {
    final double[] weights;

    Linear(StereoMolecule m, double[] weights) {
      super(m, Set.of(), null);
      this.weights = weights;
    }

    public void init(LigandPose p, double e0) {
      candidatePose = p;
    }

    public void updateState() {}

    public Map<String, Double> getContributions() {
      return Map.of("linear", getScore());
    }

    public double getScore() {
      double[] xyz = candidatePose.getCartState();
      double sum = 0;
      for (int i = 0; i < xyz.length; i++) sum += weights[i] * xyz[i];
      return sum;
    }

    public double getFGValue(double[] g) {
      for (int i = 0; i < weights.length; i++) g[i] += weights[i];
      return getScore();
    }
  }

  private static StereoMolecule molecule(String smiles) {
    var m = new SmilesParser().parseMolecule(smiles);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static LigandPose butane(double length) {
    var m = molecule("CCCC");
    var c = new Conformer(m);
    c.getCoordinates(0).set(-.4, 1.2, 0);
    c.getCoordinates(1).set(0, 0, 0);
    c.getCoordinates(2).set(length, 0, 0);
    c.getCoordinates(3).set(length + .4, 1.3, 0);
    double[] w = new double[12];
    w[2] = 1;
    return new LigandPose(c, new Linear(m, w), 0);
  }

  private static double difference(LigandPose p, int axis, double h) {
    double[] initial = p.getState(), trial = initial.clone();
    trial[axis] += h;
    p.setState(trial);
    double plus = p.getScore();
    trial[axis] = initial[axis] - h;
    p.setState(trial);
    double minus = p.getScore();
    p.setState(initial);
    return (plus - minus) / (2 * h);
  }

  private static void circle(double length) {
    var p = butane(length);
    double[] x = p.getState();
    assertEquals(7, x.length);
    for (double phi : new double[] {-Math.PI / 3, 0, Math.PI / 3}) {
      x[6] = phi;
      p.setState(x);
      double[] g = new double[7];
      Arrays.fill(g, 5);
      double expected = 1.2 * Math.cos(phi);
      assertEquals(1.2 * Math.sin(phi), p.getFGValue(g), 1e-12);
      assertEquals(0, g[0]);
      assertEquals(0, g[1]);
      assertEquals(1, g[2]);
      assertEquals(expected, difference(p, 6, 1e-5), 1e-9);
      assertEquals(expected, difference(p, 6, 5e-6), 1e-9);
      assertEquals(expected * (PIN ? length : 1), g[6], 1e-12);
    }
  }

  @Test
  void nonUnitAxis() {
    for (double d : new double[] {1.2, 1.5, 1.7}) circle(d);
    // Exercise simultaneous rotations of both ends of a chain.
    var m = molecule("CCCCCC");
    var c = new Conformer(m);
    for (int i = 0; i < 6; i++) c.getCoordinates(i).set(1.15 * i, i % 2, .4 * (i % 3));
    var b = new BondRotationHelper(m, true);
    assertEquals(3, b.getRotatableBonds().length);
    double[] w = new double[18];
    for (int i = 0; i < 18; i++) w[i] = (i % 5 - 2) * .125;
    var p = new LigandPose(c, new Linear(m, w), 0);
    var state = p.getState();
    state[0] = 1;
    state[1] = -2;
    state[3] = .2;
    state[4] = -.3;
    state[5] = .4;
    state[6] = .25;
    state[7] = -.6;
    state[8] = .85;
    p.setState(state);
    double[] g = new double[9];
    p.getFGValue(g);
    for (int i = 0; i < 3; i++) {
      var atoms = b.getTorsionAtoms()[i];
      double r = c.getCoordinates(atoms[1]).distance(c.getCoordinates(atoms[2]));
      double numeric = difference(p, 6 + i, 1e-5);
      assertEquals(numeric, difference(p, 6 + i, 5e-6), 1e-8);
      assertTrue(Math.abs(numeric) > .0001);
      assertEquals(numeric * (PIN ? r : 1), g[6 + i], 1e-8);
    }
  }

  @Test
  void unitAxis() {
    circle(1);
    var p = butane(1);
    var buffer = new double[9];
    buffer[8] = 17;
    assertSame(buffer, p.getState(buffer));
    assertEquals(17, buffer[8]);
    buffer[0] = 2;
    buffer[6] = .4;
    p.setState(Arrays.copyOf(buffer, 7));
    double[] current = p.getCartState();
    p.updateLigandCoordinates();
    assertArrayEquals(current, p.getCartState(), 1e-12);
    p.setInitialState();
    assertEquals(0, p.getState()[0]);
    assertEquals(.4, p.getState()[6], 1e-12);
    p.updateLigandCoordinates();
    assertEquals(current[0] - 2, p.getCartState()[0], 1e-12);
    assertEquals(p.getScore(), p.getContributions().get("linear"));
  }
}
