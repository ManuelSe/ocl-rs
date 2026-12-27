import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.alignment3d.PheSAAlignmentOptimizer.PheSASetting;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.phesa.*;
import com.actelion.research.chem.phesaflex.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class FlexibleGeometryTest {
  private static final boolean PIN = true;

  private static StereoMolecule molecule(double l, double shift) {
    StereoMolecule m = new SmilesParser().parseMolecule("O=C(Cl)C(=O)Cl");
    m.ensureHelperArrays(Molecule.cHelperCIP);
    m.getAtomCoordinates(0).set(-l / 2 - .6, 1, 0);
    m.getAtomCoordinates(1).set(-l / 2, 0, 0);
    m.getAtomCoordinates(2).set(-l / 2 - .875, -1.5, 0);
    m.getAtomCoordinates(3).set(l / 2, 0, 0);
    m.getAtomCoordinates(4).set(l / 2 + .6, -1, 0);
    m.getAtomCoordinates(5).set(l / 2 + .875, 1.5, 0);
    for (int i = 0; i < 6; i++) m.getAtomCoordinates(i).x += shift;
    return m;
  }

  private static EvaluableFlexibleOverlap create(double l, double shift) {
    StereoMolecule ref = molecule(l, shift), fit = molecule(l, shift);
    PheSASetting s = new PheSASetting();
    s.setPpWeight(0);
    EvaluableFlexibleOverlap e =
        new EvaluableFlexibleOverlap(
            new PheSAAlignment(ref, fit),
            ref,
            new Conformer(fit),
            new BondRotationHelper(fit, true),
            s,
            new boolean[6],
            new HashMap<>());
    e.setE0(1e6);
    return e;
  }

  private static double alpha(int atom) {
    double radius =
        switch (atom) {
          case 0, 4 -> 1.50f;
          case 1, 3 -> 1.77f;
          case 2, 5 -> 1.82f;
          default -> throw new AssertionError();
        };
    return 2.41798793102 / (radius * radius);
  }

  // Product integral of spherical Gaussians, evaluated without a lookup table.
  private static double product(int i, int j, Coordinates a, Coordinates b) {
    double x = alpha(i), y = alpha(j);
    double d = a.distance(b);
    return d < 3.2 ? 8 * Math.pow(Math.PI / (x + y), 1.5) * Math.exp(-x * y * d * d / (x + y)) : 0;
  }

  private static double overlap(Coordinates[] a, Coordinates[] b) {
    double total = 0;
    for (int i = 0; i < 6; i++) for (int j = 0; j < 6; j++) total += product(i, j, a[i], b[j]);
    return total;
  }

  private static double independent(EvaluableFlexibleOverlap e, StereoMolecule ref) {
    Coordinates[] a = ref.getAtomCoordinates(), b = e.getFitConf().getCoordinates();
    double ab = overlap(a, b);
    return -ab / (overlap(a, a) + overlap(b, b) - ab);
  }

  private static double difference(
      EvaluableFlexibleOverlap e, StereoMolecule ref, int axis, double step) {
    double[] x = e.getState(), p = x.clone(), m = x.clone();
    p[axis] += step;
    m[axis] -= step;
    e.setState(p);
    double plus = ref == null ? e.getFGValue(new double[7]) : independent(e, ref);
    e.setState(m);
    double minus = ref == null ? e.getFGValue(new double[7]) : independent(e, ref);
    e.setState(x);
    return (plus - minus) / (2 * step);
  }

  private static EvaluableFlexibleOverlap pose(double length, double shift) {
    var e = create(length, shift);
    assertEquals(7, e.getState().length);
    assertEquals(-Math.PI, e.getState()[6], 1e-12);
    e.setState(new double[] {0, 0, .5, 0, 0, 0, 1.2});
    assertEquals(18, e.getCartState().length);
    return e;
  }

  private static void checkAxis(double length) {
    var e = pose(length, 0);
    var ref = molecule(length, 0);
    double[] g = new double[7];
    assertEquals(independent(e, ref), e.getFGValue(g), 3e-5);
    double oracle = difference(e, ref, 6, 1e-5);
    assertTrue(Math.abs(oracle) > .02);
    assertEquals(oracle, difference(e, ref, 6, 5e-6), 1e-8);
    assertEquals(oracle, difference(e, null, 6, .01), 1e-4);
    assertEquals(oracle * (PIN ? length : 1), g[6], 1e-5);
  }

  @Test
  void unitBond() {
    checkAxis(1);
  }

  // alignmentshape-007
  @Test
  void torsionDerivative() {
    checkAxis(1.5);
    checkAxis(1.6);
  }

  @Test
  void centeredPivot() {
    var e = pose(1.5, 0);
    double[] g = new double[7];
    e.getFGValue(g);
    for (int i = 0; i < 6; i++) {
      double oracle = difference(e, molecule(1.5, 0), i, 1e-5);
      assertEquals(oracle, g[i], 1e-5);
      assertEquals(oracle, difference(e, null, i, .01), 1e-4);
    }
  }

  // alignmentshape-008
  @Test
  void commonTranslation() {
    var centered = create(1.5, 0);
    var displaced = create(1.5, 4);
    for (int i = 1; i <= 25; i++) {
      double[] x = {0, 0, .5, i * .01, -i * .02, .3, .05 * i};
      centered.setState(x.clone());
      displaced.setState(x.clone());
      double[] a = new double[7], b = new double[7];
      assertEquals(centered.getFGValue(a), displaced.getFGValue(b), 1e-12);
      for (int j : new int[] {0, 1, 2, 6}) assertEquals(a[j], b[j], 1e-12);
      double error = 0;
      for (int j = 3; j < 6; j++) error = Math.max(error, Math.abs(a[j] - b[j]));
      if (PIN) assertTrue(error > 1e-10);
      else assertEquals(0, error, 1e-12);
    }
    var original = pose(1.5, 0);
    for (double shift : new double[] {4, -3}) {
      var moved = pose(1.5, shift);
      double[] a = new double[7], b = new double[7];
      assertEquals(original.getFGValue(a), moved.getFGValue(b), 1e-12);
      for (int i : new int[] {0, 1, 2, 3, 6}) assertEquals(a[i], b[i], 1e-12);
      // An erroneous origin pivot adds the torque shift cross translation gradient.
      assertEquals(a[4] - (PIN ? shift * a[2] : 0), b[4], 1e-12);
      assertEquals(a[5] + (PIN ? shift * a[1] : 0), b[5], 1e-12);
      for (int i : new int[] {4, 5}) {
        assertEquals(a[i], difference(moved, molecule(1.5, shift), i, 1e-5), 1e-5);
        assertEquals(a[i], difference(moved, null, i, .01), 1e-4);
      }
    }
  }

  @Test
  void atomicOverlap() {
    var e = pose(1.5, 0);
    var ref = molecule(1.5, 0);
    double[] g = new double[18];
    assertEquals(
        overlap(ref.getAtomCoordinates(), e.getFitConf().getCoordinates()),
        e.getFGValueShape(g),
        .003);
    assertTrue(Arrays.stream(g).anyMatch(x -> x != 0));
  }

  // alignmentshape-009
  @Test
  void referenceVolume() {
    // In a diatomic the six internal variables fit in the six Cartesian slots.
    // Both atoms appear at the origin if these two coordinate systems are confused.
    var fit = new SmilesParser().parseMolecule("ClCl");
    fit.ensureHelperArrays(Molecule.cHelperCIP);
    fit.getAtomCoordinates(0).set(-1, 0, 0);
    fit.getAtomCoordinates(1).set(1, 0, 0);
    var reference = new StereoMolecule(fit);
    var two =
        new EvaluableFlexibleOverlap(
            new PheSAAlignment(reference, fit),
            reference,
            new Conformer(fit),
            new BondRotationHelper(fit, true),
            new PheSASetting(),
            new boolean[2],
            new HashMap<>());
    two.setState(new double[6]);
    double before = two.getFGValueShape(new double[6]);
    var volume = (MolecularVolume) two.getAlignment().getRefMolGauss();
    volume
        .getVolumeGaussians()
        .add(
            new VolumeGaussian(
                0,
                17,
                reference.getAtomCoordinates(0),
                new Coordinates(1, 0, 0),
                VolumeGaussian.INCLUSION));
    double addedPair = two.getFGValueShape(new double[6]) - before;
    double expected = 2 * product(2, 2, new Coordinates(), new Coordinates(PIN ? 0 : 1, 0, 0));
    assertEquals(expected, addedPair, .0007);

    for (int role : new int[] {VolumeGaussian.INCLUSION, VolumeGaussian.EXCLUSION}) {
      var e = pose(1.5, 0);
      double[] base = new double[18], actual = new double[18];
      double initial = e.getFGValueShape(base);
      var ref = (MolecularVolume) e.getAlignment().getRefMolGauss();
      var c = molecule(1.5, 0).getAtomCoordinates(0);
      var v = new VolumeGaussian(0, 8, c, new Coordinates(.5, 0, 0), role);
      ref.getVolumeGaussians().add(v);
      if (PIN) {
        assertThrows(ArrayIndexOutOfBoundsException.class, () -> e.getFGValueShape(actual));
      } else {
        double observed = e.getFGValueShape(actual) - initial;
        double added = 0;
        for (int j = 0; j < 6; j++) {
          Coordinates point = e.getFitConf().getCoordinates(j);
          Coordinates center = c.addC(new Coordinates(.5, 0, 0));
          double pair = role * product(0, j, center, point);
          added += pair;
          double factor = -2 * alpha(0) * alpha(j) / (alpha(0) + alpha(j)) * pair;
          Coordinates delta = point.subC(center).scale(factor);
          int k = j * 3;
          for (double component : new double[] {delta.x, delta.y, delta.z}) {
            assertEquals(component, actual[k] - base[k], .0004);
            k++;
          }
        }
        assertTrue(Math.abs(added) > 1);
        assertEquals(added, observed, .001);
      }
      ref.getVolumeGaussians().clear();
      assertEquals(initial, e.getFGValueShape(actual));
      assertArrayEquals(base, actual);
    }
  }
}
