import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.alignment3d.PheSAAlignmentOptimizer.PheSASetting;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.phesa.*;
import com.actelion.research.chem.phesa.pharmacophore.pp.*;
import com.actelion.research.chem.phesaflex.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class FlexibleFeatureTest {
  private static final boolean PIN = true;
  private static final String CO = "O=C(Cl)Cl";
  private static final double C = 2.41798793102 / (1.77f * (double) 1.77f);
  private static final double CL = 2.41798793102 / (1.82f * (double) 1.82f);

  private static StereoMolecule mol(String s) {
    var m = new SmilesParser().parseMolecule(s);
    if (s.equals("CC")
        || s.equals("CCCC")
        || s.equals("CO")
        || s.startsWith("c1")
        || s.startsWith("CC("))
      m = new ConformerGenerator(12345L, null, false).getOneConformer(m).toMolecule(null);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    if (s.equals("ClCl")) {
      m.getAtomCoordinates(0).set(0, 0, 0);
      m.getAtomCoordinates(1).set(2.02, 0, 0);
    }
    if (!s.equals("ClCl")) {
      // Isolate center derivatives from the separate rotation-origin discrepancy.
      Coordinates center = new Coordinates();
      for (int i = 0; i < m.getAllAtoms(); i++) center.add(m.getAtomCoordinates(i));
      center.scale(1.0 / m.getAllAtoms());
      for (int i = 0; i < m.getAllAtoms(); i++) m.getAtomCoordinates(i).sub(center);
    }
    return m;
  }

  private static EvaluableFlexibleOverlap make(String a, String b, double weight) {
    var ref = mol(a);
    var fit = mol(b);
    var settings = new PheSASetting();
    assertEquals(.5, settings.getPpWeight());
    settings.setPpWeight(weight);
    var rv = new MolecularVolume(ref);
    var fv = new MolecularVolume(fit);
    var f = new FlexibleShapeAlignment(ref, fit, rv, fv);
    f.setSettings(settings);
    assertEquals(weight, f.getSettings().getPpWeight());
    boolean[] h = new boolean[fit.getAllAtoms()];
    Arrays.fill(h, fit.getAtoms(), h.length, true);
    var e =
        new EvaluableFlexibleOverlap(
            new PheSAAlignment(rv, fv),
            ref,
            new Conformer(fit),
            new BondRotationHelper(fit, true),
            f.getSettings(),
            h,
            new HashMap<>());
    e.setE0(1e6);
    e.setState(e.getState());
    return e;
  }

  private static double integral(double alpha, double distance) {
    return 8 * Math.pow(Math.PI / (2 * alpha), 1.5) * Math.exp(-alpha * distance * distance / 2);
  }

  private static void near(double exact, double seen) {
    assertEquals(exact, seen, Math.abs(exact) * 1.3e-5 + 1e-10);
  }

  @Test
  void selfOverlap() {
    var e = make("ClCl", "ClCl", 0);
    var v = e.getAlignment().getMolGauss();
    var a = v.getAtomicGaussians().get(0);
    var b = v.getAtomicGaussians().get(1);
    double pair = integral(CL, 2.02);
    double slope = -2 * CL * 2.02 * pair;
    for (boolean rigid : new boolean[] {false, true}) {
      double[] g = new double[6];
      near(pair, e.getGradientContributionSelf(a, b, g, rigid));
      near(slope, g[3]);
      assertEquals(0, g[0]);
      Arrays.fill(g, 22);
      near(2 * (integral(CL, 0) + pair), e.getFGValueShapeSelf(g, v, rigid));
      near(slope, g[3]);
      assertEquals(-g[3], g[0], 1e-12);
      for (int i : new int[] {1, 2, 4, 5}) assertEquals(0, g[i], 1e-12);
    }
    var state = new double[6];
    assertSame(state, e.getState(state));
    state[1] = .35;
    assertEquals(0, e.getState()[1]);
    e.setState(state);
    assertArrayEquals(new double[] {0, .35, 0, 2.02, .35, 0}, e.getCartState(), 1e-12);
    e.setInitialState();
    e.updateLigandCoordinates();
    assertArrayEquals(new double[] {0, 0, 0, 2.02, 0, 0}, e.getCartState(), 1e-12);
  }

  private static double at(EvaluableFlexibleOverlap e, double shift, double[] g) {
    double[] q = e.getState();
    q[0] = shift;
    e.setState(q);
    return e.getFGValue(g);
  }

  private static double derivative(EvaluableFlexibleOverlap e, double x) {
    int n = e.getState().length;
    return (at(e, x + .01, new double[n]) - at(e, x - .01, new double[n])) / .02;
  }

  @Test
  void featureControls() {
    for (String a : new String[] {CO, "ClCl"}) {
      var e = make(a, a.equals(CO) ? "ClCl" : CO, 1);
      assertEquals(0, at(e, 0, new double[6]));
      assertEquals(0, e.getFGValuePP());
    }
    var e = make(CO, CO, 0);
    var f = e.getAlignment().getMolGauss();
    var r = e.getAlignment().getRefMolGauss();
    int count = f.getPPGaussians().size();
    assertTrue(count > 0);
    for (var pp : f.getPPGaussians()) assertEquals(0, pp.getAtomId());
    double[] g = new double[6];
    at(e, .4, g);
    near(count * count * integral(C, .4), e.getFGValuePP());
    near(count * count * integral(C, 0), e.getFGValueSelfPP(f, false));
    near(count * count * integral(C, 0), e.getFGValueSelfPP(r, true));
    assertEquals(derivative(e, .4), g[0], .002);
    assertTrue(g[0] > .1);
  }

  @Test
  void emptyFeatures() {
    for (String a : new String[] {"ClCl", "CC", "CCCC"}) {
      for (double weight : new double[] {0, .5, 1}) {
        var e = make(a, a, weight);
        assertTrue(e.getAlignment().getMolGauss().getPPGaussians().isEmpty());
        double[] g = new double[e.getState().length];
        assertEquals(PIN ? Double.NaN : -1, at(e, 0, g), 1e-10);
        for (double x : g) assertEquals(0, x, 1e-10);
        double value = at(e, .4, new double[g.length]);
        if (PIN) assertTrue(Double.isNaN(value));
        else if (weight == 1) assertEquals(-1, value);
        else assertTrue(value > -1 && value < 0);
      }
    }
  }

  @Test
  void featureDerivative() {
    for (String a : new String[] {CO, "CO", "c1ccccc1", "CC(=O)[O-]", "O=C(Cl)C(=O)Cl"}) {
      for (double weight : new double[] {.5, 1}) {
        var e = make(a, a, weight);
        int n = e.getState().length;
        var shape = make(a, a, 0);
        double[] base = new double[n];
        double value = at(shape, .4, base);
        double[] g = new double[n];
        double actual = at(e, .4, g);
        double slope = derivative(e, .4);
        assertTrue(slope > .05, a);
        if (a.equals(CO)) {
          double t = Math.exp(-C * .4 * .4 / 2);
          assertEquals((1 - weight) * value - weight * t / (2 - t), actual, 3e-5);
          double ds = 2 * C * .4 * t / Math.pow(2 - t, 2);
          assertEquals((1 - weight) * base[0] + (PIN ? 0 : weight * ds), g[0], 2e-5);
        }
        if (PIN) {
          assertEquals((1 - weight) * base[0], g[0], 1e-12, a);
          assertTrue(Math.abs(slope - g[0]) > .02, a);
        } else assertEquals(slope, g[0], .002, a);
      }
    }
  }

  @Test
  void weightedCenters() {
    var e = make("ClCl", "ClCl", 1);
    var f = e.getAlignment().getMolGauss();
    var r = e.getAlignment().getRefMolGauss();
    var type = IPharmacophorePoint.Functionality.ACCEPTOR;
    var a = new PPGaussian(6, new SimplePharmacophorePoint(0, new Coordinates(), type));
    var b = new PPGaussian(8, new SimplePharmacophorePoint(1, new Coordinates(2.02, 0, 0), type));
    a.setWeight(.75);
    f.setPPGaussians(List.of(a, b));
    r.setPPGaussians(List.of(a, b));
    double o = 2.41798793102 / (1.5 * 1.5);
    double pref = 8 * Math.pow(Math.PI / (C + o), 1.5);
    double numerator = C * o * 2.02 * 2.02;
    double common = numerator / (C + o);
    double exact = .75 * integral(C, 0) + integral(o, 0) + 1.75 * pref * Math.exp(-common);
    double old =
        .75 * integral(C, 0)
            + integral(o, 0)
            + pref * (.75 * Math.exp(-numerator / (2 * o)) + Math.exp(-numerator / (2 * C)));
    near(exact, e.getFGValuePP());
    near(PIN ? old : exact, e.getFGValueSelfPP(f, false));
    assertTrue(Math.abs(exact - old) > .01);
  }

  @Test
  void featureRotation() {
    for (String s : new String[] {"CO", "CC(=O)[O-]", "O=C(Cl)C(=O)Cl"}) {
      var e = make(s, s, 1);
      var v = e.getState();
      v[0] = .4;
      v[1] = -.2;
      v[4] = .25;
      double[] g = new double[v.length];
      e.setState(v);
      e.getFGValue(g);
      double largest = 0;
      for (int i = 3; i < 6; i++) {
        v[i] += .01;
        e.setState(v);
        double a = e.getFGValue(new double[v.length]);
        v[i] -= .02;
        e.setState(v);
        double b = e.getFGValue(new double[v.length]);
        v[i] += .01;
        double slope = (a - b) / .02;
        largest = Math.max(largest, Math.abs(slope));
        assertEquals(PIN ? 0 : slope, g[i], .002, s);
      }
      assertTrue(largest > .01, s);
    }
  }
}
