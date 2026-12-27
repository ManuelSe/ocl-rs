import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.phesa.*;
import com.actelion.research.chem.phesa.pharmacophore.pp.IPharmacophorePoint.Functionality;
import com.actelion.research.chem.phesa.pharmacophore.pp.PPGaussian;
import com.actelion.research.chem.phesa.pharmacophore.pp.SimplePharmacophorePoint;
import java.util.*;
import org.junit.jupiter.api.Test;

class RigidOverlapTest {
  private static final boolean PIN = true;
  private static final double HEIGHT = 2.82842712475;
  private static final double ALPHA = 2.41798793102;
  private static final double CARBON = 1.77f, OXYGEN = 1.50f;
  private static final double[] START = {.27, -.32, .41, .22, -.31, .13};
  private static final double[] SECOND = {-.33, .26, .05, -.4, .3, -.6};
  private static final double[] THIRD = {.15, .17, -.61, .31, .2, .09};
  private static final double[][] REF = {{.2, -.55, .35}, {-.3, .9, .1}, {.7, .2, -.45}};
  private static final double[][] FIT = {{1, 0, 0}, {-1, 0, 0}, {.1, .9, -.3}};

  private static Coordinates point(double[] v, double offset) {
    return new Coordinates(v[0] + offset, v[1] - 2 * offset, v[2] + 3 * offset);
  }

  private static PheSAAlignment alignment(double offset) {
    var ref = new ShapeVolume();
    var fit = new ShapeVolume();
    for (int i = 0; i < 2; i++) {
      ref.addAtomVolume(new AtomicGaussian(i, i == 0 ? 8 : 6, point(REF[i], offset)));
      fit.addAtomVolume(new AtomicGaussian(i, 6, point(FIT[i], offset)));
    }
    var refFeature =
        new PPGaussian(
            8, new SimplePharmacophorePoint(2, point(REF[2], offset), Functionality.ACCEPTOR));
    refFeature.setWeight(1.25);
    ref.addPharmacophorePoint(refFeature);
    fit.addPharmacophorePoint(
        new PPGaussian(
            8, new SimplePharmacophorePoint(2, point(FIT[2], offset), Functionality.ACCEPTOR)));
    // This donor is close but has a different interaction class.
    fit.addPharmacophorePoint(
        new PPGaussian(
            8, new SimplePharmacophorePoint(3, point(REF[2], offset), Functionality.DONOR)));
    return new PheSAAlignment(ref, fit, .37);
  }

  private static double[] apply(double[] v, double[] state) {
    double angle = Math.hypot(Math.hypot(state[0], state[1]), state[2]);
    double cos = Math.cos(angle), sinc = angle == 0 ? 1 : Math.sin(angle) / angle;
    double dot = state[0] * v[0] + state[1] * v[1] + state[2] * v[2];
    double axial = angle == 0 ? 0 : dot * (1 - cos) / (angle * angle);
    double[] p = new double[3];
    for (int i = 0; i < 3; i++) {
      int j = (i + 1) % 3, k = (i + 2) % 3;
      p[i] =
          cos * v[i] + sinc * (state[j] * v[k] - state[k] * v[j]) + axial * state[i] + state[i + 3];
    }
    return p;
  }

  // The two atomic pairs per reference site plus one compatible feature pair.
  private static double pair(int index, double[] state, double weight, boolean interpolate) {
    int i = index == 4 ? 2 : index / 2, j = index == 4 ? 2 : index % 2;
    var p = apply(FIT[j], state);
    double r2 = 0;
    for (int k = 0; k < 3; k++) r2 += Math.pow(REF[i][k] - p[k], 2);
    assertTrue(r2 < 3.2 * 3.2);
    double a = ALPHA / Math.pow(i == 1 ? CARBON : OXYGEN, 2);
    double b = ALPHA / Math.pow(j == 2 ? OXYGEN : CARBON, 2);
    double q = a * b * r2 / (a + b);
    double decay = Math.exp(-q);
    if (interpolate) {
      double x = 100 * q;
      int lo = (int) Math.floor(x);
      decay = (lo + 1 - x) * Math.exp(-lo / 100.) + (x - lo) * Math.exp(-(lo + 1) / 100.);
    }
    return -(index == 4 ? 1.25 * weight : 1 - weight)
        * HEIGHT
        * HEIGHT
        * Math.pow(Math.PI / (a + b), 1.5)
        * decay;
  }

  private static void verify(EvaluableOverlap e, double[] state, double weight) {
    verify(e, state, weight, 0);
  }

  private static void verify(EvaluableOverlap e, double[] state, double weight, int role) {
    assertArrayEquals(state, e.getState());
    double[] grad = new double[6];
    Arrays.fill(grad, Double.NaN);
    double value = e.getFGValue(grad);
    double exact = 0, interpolated = 0;
    for (int pair = 0; pair < 5; pair++) {
      int count = pair < 2 ? 1 + role : 1;
      exact += count * pair(pair, state, weight, false);
      interpolated += count * pair(pair, state, weight, true);
    }
    assertEquals(interpolated, value, 2e-12);
    assertEquals(exact, value, 1.27e-5 * Math.abs(exact));
    for (double h : new double[] {2e-5, 1e-5})
      for (int k = 0; k < 6; k++) {
        var plus = state.clone();
        plus[k] += h;
        var minus = state.clone();
        minus[k] -= h;
        double derivative = 0, bound = 0;
        for (int pair = 0; pair < 5; pair++) {
          double diff =
              (pair(pair, plus, weight, false) - pair(pair, minus, weight, false)) / (2 * h);
          if (pair < 2) diff *= 1 + role;
          derivative += diff;
          bound += Math.abs(diff);
        }
        // OCL multiplies the smooth derivative factor by the interpolated overlap.
        assertEquals(derivative, grad[k], 1.27e-5 * bound + 2e-8);
      }
    assertArrayEquals(state, e.getState());
  }

  @Test
  void smoothOverlap() {
    for (double weight : new double[] {0, .23, .5, 1}) {
      var a = alignment(0);
      var e =
          weight == .5
              ? new EvaluableOverlap(a, new double[6])
              : new EvaluableOverlap(a, new double[6], weight);
      assertSame(a, e.getAlignment());
      var random = new Random(191);
      for (int i = 0; i < 32; i++) {
        double[] state = new double[6];
        if (i > 0)
          for (int j = 0; j < 6; j++) state[j] = (random.nextDouble() - .5) * (j < 3 ? 1.2 : .75);
        e.setState(state);
        verify(e, state, weight);
      }
    }
  }

  @Test
  void signedReference() {
    for (int role : new int[] {VolumeGaussian.INCLUSION, VolumeGaussian.EXCLUSION}) {
      var a = alignment(0);
      var ref = a.getRefMolGauss();
      var extra = new VolumeGaussian(0, 8, point(REF[0], 0), new Coordinates(), role);
      var volume =
          new MolecularVolume(
              ref.getAtomicGaussians(), ref.getPPGaussians(), List.of(extra), List.of());
      var e =
          new EvaluableOverlap(
              new PheSAAlignment(volume, a.getMolGauss(), .37), new double[6], .23);
      for (double[] state : List.of(START, SECOND, THIRD)) {
        e.setState(state);
        // The extra sphere either cancels or doubles both pairs involving reference oxygen.
        verify(e, state, .23, role);
      }
    }
  }

  @Test
  void cutoffAndState() {
    var a = new ShapeVolume();
    a.addAtomVolume(new AtomicGaussian(0, 6, new Coordinates()));
    var b = new ShapeVolume();
    b.addAtomVolume(new AtomicGaussian(0, 6, new Coordinates()));
    var e = new EvaluableOverlap(new PheSAAlignment(a, b, 1), new double[6]);
    double width = ALPHA / (CARBON * CARBON);
    double expected = -.5 * HEIGHT * HEIGHT * Math.pow(Math.PI / (2 * width), 1.5);
    double[] g = new double[6];
    assertEquals(expected, e.getFGValue(g), 1e-12);
    assertArrayEquals(new double[6], g, 1e-12);
    for (double r : new double[] {Math.nextDown(3.2), 3.2, Math.nextUp(3.2)}) {
      e.setState(new double[] {0, 0, 0, r, 0, 0});
      double score = e.getFGValue(g);
      if (r < 3.2) {
        assertTrue(score < 0);
        assertEquals(-width * r * score, g[3], 1e-12);
      } else {
        assertEquals(0, score);
        assertArrayEquals(new double[6], g, 1e-12);
      }
      double[] out = {0, 0, 0, 0, 0, 0, 99};
      assertSame(out, e.getState(out));
      assertEquals(99, out[6]);
      out[3] = 17;
      assertEquals(r, e.getState()[3]);
    }
  }

  @Test
  void updatedCenters() {
    var a = alignment(0);
    var fit = a.getMolGauss();
    var c = new Conformer(new SmilesParser().parseMolecule("CCOO"));
    for (int i = 0; i < 4; i++) c.getCoordinates(i).set(i, -2 * i, .5 * i);
    fit.update(c);
    for (int i = 0; i < 4; i++) {
      Gaussian3D g = i < 2 ? fit.getAtomicGaussians().get(i) : fit.getPPGaussians().get(i - 2);
      assertEquals(0, g.getCenter().distance(c.getCoordinates(i)), 1e-14);
      assertNotSame(g.getCenter(), c.getCoordinates(i));
    }
    var atom = fit.getAtomicGaussians().get(1);
    atom.setAtomId(3);
    atom.setAtomicNo(8);
    fit.update(c);
    assertEquals(3, atom.getAtomId());
    assertEquals(8, atom.getAtomicNo());
    assertEquals(0, atom.getCenter().distance(c.getCoordinates(3)));
    assertEquals(HEIGHT, atom.getHeight());
    assertEquals(ALPHA / (OXYGEN * OXYGEN), atom.getWidth(), 1e-14);
    assertEquals(4 * Math.PI * Math.pow(OXYGEN, 3) / 3, atom.getVolume(), 1e-14);
  }

  @Test
  void copyEvaluation() {
    for (double offset : new double[] {0, .25, 3.5})
      for (double w : new double[] {0, .23, .5, 1}) {
        var a = alignment(offset);
        var e = new EvaluableOverlap(a, START.clone(), w);
        var fit = a.getMolGauss();
        String before = fit.encode();
        double[] gradient = new double[6];
        double value = e.getFGValue(gradient);
        var copy = new EvaluableOverlap(e);
        var clone = e.clone();
        for (var x : List.of(copy, clone)) {
          assertNotSame(x, e);
          assertSame(a, x.getAlignment());
          assertArrayEquals(START, x.getState());
          if (PIN) {
            assertThrows(NullPointerException.class, () -> x.getFGValue(new double[6]));
          } else {
            double[] g = new double[6];
            assertEquals(value, x.getFGValue(g), 1e-12);
            assertArrayEquals(gradient, g, 1e-12);
            verify(x, START, w);
          }
        }
        assertEquals(before, fit.encode());
        assertEquals(value, e.getFGValue(new double[6]), 1e-12);
      }
  }

  @Test
  void copyBeforeEvaluation() {
    var acetone = new SmilesParser().parseMolecule("CC(=O)C");
    acetone.getAtomCoordinates(0).set(-.75, 1.3, 0);
    acetone.getAtomCoordinates(1).set(0, 0, 0);
    acetone.getAtomCoordinates(2).set(1.22, 0, 0);
    acetone.getAtomCoordinates(3).set(-.75, -1.3, 0);
    acetone.ensureHelperArrays(Molecule.cHelperCIP);
    var fit = new StereoMolecule(acetone);
    fit.translate(.35, -.22, .15);
    var a = new PheSAAlignment(acetone, fit);
    assertEquals(2, a.getMolGauss().getPPGaussians().size());
    var original = new EvaluableOverlap(a, START.clone());
    var copy = original.clone();
    double[] gradient = new double[6];
    double expected = original.getFGValue(gradient);
    assertTrue(expected < 0);
    var out = new double[6];
    if (PIN) assertThrows(NullPointerException.class, () -> copy.getFGValue(out));
    else {
      assertEquals(expected, copy.getFGValue(out), 1e-12);
      assertArrayEquals(gradient, out, 1e-12);
      copy.setState(SECOND);
      assertNotEquals(expected, copy.getFGValue(out));
      assertEquals(expected, original.getFGValue(out), 1e-12);
      assertArrayEquals(gradient, out, 1e-12);
    }
  }

  @Test
  void separatePoses() {
    var backing = START.clone();
    var a = alignment(0);
    var e = new EvaluableOverlap(a, backing, .23);
    var copy = new EvaluableOverlap(e);
    var clone = e.clone();
    copy.setState(SECOND);
    assertArrayEquals(PIN ? SECOND : START, backing);
    assertArrayEquals(PIN ? SECOND : START, e.getState());
    assertArrayEquals(PIN ? SECOND : START, clone.getState());
    e.setState(THIRD);
    assertArrayEquals(PIN ? THIRD : SECOND, copy.getState());
    assertArrayEquals(PIN ? THIRD : START, clone.getState());
    clone.setState(new double[6]);
    if (PIN) {
      assertArrayEquals(new double[6], copy.getState());
      assertArrayEquals(new double[6], e.getState());
    } else {
      verify(e, THIRD, .23);
      verify(copy, SECOND, .23);
      verify(clone, new double[6], .23);
      verify(e, THIRD, .23);
    }
  }
}
