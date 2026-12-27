import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.forcefield.mmff.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class NonbondedCutoffTest {
  // Fixed corner labels, independent of insertion order.
  private static final int[][] PAIRS = {
    {0, 1, 3}, {2, 3, 3}, {0, 3, 4}, {1, 2, 4}, {0, 2, 5}, {1, 3, 5}
  };

  private static int ion(int mask, int corner) {
    return (mask >>> corner) & 1;
  }

  private static double[] positions(int scale, int[] order) {
    double[] p = new double[12];
    for (int i = 0; i < 4; i++) {
      int c = order[i];
      p[3 * i] = 7;
      p[3 * i + 1] = 11 - (c == 1 || c == 2 ? 3 * scale : 0);
      p[3 * i + 2] = -3 + (c >= 2 ? 4 * scale : 0);
    }
    return p;
  }

  private static StereoMolecule rectangle(int mask, int scale, int[] order) {
    var m = new StereoMolecule();
    for (int c : order) {
      boolean sodium = ion(mask, c) == 0;
      m.setAtomCharge(m.addAtom(sodium ? 11 : 17), sodium ? 1 : -1);
    }
    m.ensureHelperArrays(StereoMolecule.cHelperCIP);
    double[] p = positions(scale, order);
    for (int i = 0; i < 4; i++) m.getAtomCoordinates(i).set(p[3 * i], p[3 * i + 1], p[3 * i + 2]);
    return m;
  }

  private static int key(int i, int j) {
    return 4 * Math.min(i, j) + Math.max(i, j);
  }

  @Test
  void selectedPairs() throws Exception {
    initialize(MMFF94);
    var t = table(MMFF94);
    for (int mask = 0; mask < 16; mask++)
      for (int[] order : new int[][] {{0, 1, 2, 3}, {2, 0, 3, 1}})
        for (int scale : new int[] {1, 20}) {
          var m = new MMFFMolecule(rectangle(mask, scale, order));
          var sep = new Separation(m);
          for (double r : new double[] {3 * scale, 4 * scale, 5 * scale})
            for (double cut : new double[] {Math.nextDown(r), r, Math.nextUp(r)}) {
              var expected = new TreeSet<Integer>();
              for (var pair : PAIRS) if (pair[2] * scale < cut) expected.add(key(pair[0], pair[1]));
              var vd = new TreeSet<Integer>();
              for (var e : VanDerWaals.findIn(t, m, sep, cut))
                assertTrue(vd.add(key(order[e.a1], order[e.a2])));
              assertEquals(expected, vd);
              var el = new TreeSet<Integer>();
              for (var e : Electrostatic.findIn(t, m, sep, cut, false, 1))
                assertTrue(el.add(key(order[e.a1], order[e.a2])));
              assertEquals(expected, el);
            }
        }
  }

  // Independent 42-digit decimal combinations of vanderwaals.csv types 93 and 90.
  private static final double[] R = {3.18108291506820266, 4.32907774406010487, 4.83549804620494127};
  private static final double[] EPS = {.069918659802103553, .06781126774210365, .27633345741956826};

  private static void checkEnergy(
      int mask, int terms, double cut, int original, int current, double actual) {
    double expected = 0, bound = 0;
    for (var pair : PAIRS) {
      if (pair[2] * original >= cut) continue;
      int k = ion(mask, pair[0]) + ion(mask, pair[1]);
      double r = pair[2] * current;
      double t = r / R[k];
      double vd =
          (terms & 1) == 0
              ? 0
              : EPS[k] * Math.pow(1.07 / (t + .07), 7) * (1.12 / (Math.pow(t, 7) + .12) - 2);
      double el = (terms & 2) == 0 ? 0 : (k == 1 ? -1 : 1) * 332.0716 / (r + .05);
      expected += vd + el;
      bound += Math.abs(vd) + Math.abs(el);
    }
    assertEquals(expected, actual, bound * 1e-13);
  }

  // At 60-100 Å the MMFF normalization is exactly the initial factor 0.1.
  // Derivative for uniform dilation is sum_i r_i dot grad_i.
  private static void checkDilation(
      ForceFieldMMFF94 field, int mask, int terms, double cut, int original) {
    double expected = 0, bound = 0;
    for (var pair : PAIRS) {
      if (pair[2] * original >= cut) continue;
      int k = ion(mask, pair[0]) + ion(mask, pair[1]);
      double r = pair[2] * 20;
      double t = r / R[k], u = Math.pow(t, 7), v = u + .12;
      double vd =
          (terms & 1) == 0
              ? 0
              : -7
                  * EPS[k]
                  * Math.pow(1.07 / (t + .07), 7)
                  * (t / (t + .07) * (1.12 / v - 2) + 1.12 * u / (v * v));
      double el = (terms & 2) == 0 ? 0 : (k == 1 ? 1 : -1) * 332.0716 * r / Math.pow(r + .05, 2);
      expected += vd + el;
      bound += Math.abs(vd) + Math.abs(el);
    }
    double[] p = field.getCurrentPositions(), g = new double[p.length];
    assertEquals(.1, field.updateGradient());
    field.addGradient(g);
    double actual = 0;
    for (int i = 0; i < p.length; i++) actual += p[i] * g[i];
    assertEquals(.1 * expected, actual, bound * 1e-14);
  }

  @Test
  void retainedMembership() throws Exception {
    initialize(MMFF94);
    int[] order = {2, 0, 3, 1};
    for (int mask = 0; mask < 16; mask++)
      for (int terms = 0; terms < 4; terms++)
        for (double cut :
            new double[] {3, Math.nextUp(3.0), 4, Math.nextUp(4.0), 5, Math.nextUp(5.0), 100})
          for (int scale : new int[] {1, 20}) {
            var options = new HashMap<String, Object>();
            if (cut != 100) options.put("nonbonded cutoff", cut);
            if ((terms & 1) == 0) options.put("van der waals", false);
            if ((terms & 2) == 0) options.put("electrostatic", false);
            var field = new ForceFieldMMFF94(rectangle(mask, scale, order), MMFF94, options);
            checkEnergy(mask, terms, cut, scale, scale, field.getTotalEnergy());
            if (scale == 20) checkDilation(field, mask, terms, cut, scale);
            int moved = 21 - scale;
            double[] p = positions(moved, order);
            checkEnergy(mask, terms, cut, scale, moved, field.getTotalEnergy(p));
            assertArrayEquals(positions(scale, order), field.getCurrentPositions());
            field.setState(p);
            checkEnergy(mask, terms, cut, scale, moved, field.getTotalEnergy());
            if (moved == 20) checkDilation(field, mask, terms, cut, scale);
            assertArrayEquals(p, field.getCurrentPositions());
          }
  }
}
