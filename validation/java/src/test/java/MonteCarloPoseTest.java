import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.docking.DockingUtils;
import com.actelion.research.chem.optimization.MCHelper;
import java.util.Random;
import org.junit.jupiter.api.Test;

class MonteCarloPoseTest {
  // force-011
  private static final boolean PIN = true;
  private static final double EPS = 2e-14;

  private static StereoMolecule molecule(String s) {
    var m = new SmilesParser().parseMolecule(s);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  // Force a particular branch. Drawing extra values or an unexpected index fails immediately.
  private static final class Draws extends Random {
    private final double[] values;
    private int next;

    Draws(double... values) {
      this.values = values;
    }

    @Override
    public double nextDouble() {
      return values[next++];
    }

    @Override
    public boolean nextBoolean() {
      return nextDouble() >= .5;
    }

    @Override
    public int nextInt(int bound) {
      return (int) (bound * nextDouble());
    }

    void done() {
      assertEquals(values.length, next);
    }
  }

  @Test
  void singleSiteRotation() {
    for (String s : new String[] {"O", "[Na+]", "C"}) {
      var m = molecule(s);
      m.getAtomCoordinates(0).set(3, 4, 5);
      var conf = new Conformer(m);
      var random = new Random(1024);
      var helper = new MCHelper(new BondRotationHelper(m), null, random);
      assertEquals(0, helper.getGyrationRadius(conf));
      var ref = new Random(1024);
      assertEquals(1, (int) (3 * ref.nextDouble()));
      DockingUtils.randomVectorInSphere(ref);
      double[] before = {1, 2, 3, .2, .3, .4}, state = before.clone();
      helper.randomPerturbation(conf, state);
      if (PIN) assertArrayEquals(new double[] {1, 2, 3, Double.NaN, Double.NaN, Double.NaN}, state);
      else assertArrayEquals(before, state);
      assertEquals(ref.nextLong(), random.nextLong());
      assertEquals(3, conf.getX(0));
    }
  }

  @Test
  void rigidMoves() {
    var m = molecule("CO");
    m.getAtomCoordinates(0).set(4, -3, 0);
    m.getAtomCoordinates(1).set(4, -3, 1.5);
    var conf = new Conformer(m);
    var draws = new Draws(0, 0, .5, .5, .75, .25, .5, .5, .5, .5, .6875);
    var helper = new MCHelper(new BondRotationHelper(m), null, draws);
    assertEquals(.75, helper.getGyrationRadius(conf));
    double[] state = {2, 3, 4, 0, 0, 0};
    // Reject a point exactly on the unit sphere before translating.
    helper.randomPerturbation(conf, state);
    assertArrayEquals(new double[] {3, 2, 4, 0, 0, 0}, state);
    // Positive z rotation through 2 * 0.375 / 0.75 radians.
    helper.randomPerturbation(conf, state);
    assertArrayEquals(new double[] {3, 2, 4, 0, 0, 1}, state, EPS);
    draws.done();
    assertEquals(4, conf.getX(0));
    assertEquals(-3, conf.getY(0));
    assertEquals(1.5, conf.getZ(1));
  }

  @Test
  void pairwiseRadius() {
    var m = molecule("CCO");
    int h = m.addAtom(1);
    m.addBond(2, h, Molecule.cBondTypeSingle);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    assertEquals(3, m.getAtoms());
    assertEquals(4, m.getAllAtoms());
    var helper = new MCHelper(new BondRotationHelper(m), null, new Draws());
    for (double s : new double[] {1, 2, -1}) {
      m.getAtomCoordinates(0).set(0, 1.5 * s, 0);
      m.getAtomCoordinates(1).set(0, 0, 0);
      m.getAtomCoordinates(2).set(1.4 * s, -.5 * s, 0);
      m.getAtomCoordinates(3).set(1.4 * s, -.5 * s, s);
      double rg = Math.abs(s) * Math.sqrt(2.25 + 2.21 + 5.96) / 3;
      assertEquals(rg, helper.getGyrationRadius(new Conformer(m)), EPS);
      for (int i = 0; i < 4; i++) {
        var p = m.getAtomCoordinates(i);
        p.set(3 - p.y, 4 + p.x, 5 + p.z);
      }
      assertEquals(rg, helper.getGyrationRadius(new Conformer(m)), EPS);
    }
  }

  @Test
  void restrictedTorsions() {
    var m = molecule("CCCCC");
    var conf = new Conformer(m);
    var torsions = new BondRotationHelper(m);
    assertEquals(2, torsions.getRotatableBonds().length);
    var draws = new Draws(.5, .9, .1, .95, .5, .1, .25);
    var helper = new MCHelper(new BondRotationHelper(molecule("CC")), new int[] {1}, draws);
    double[] state = {1, 2, 3, 0, 0, 0, -.75 * Math.PI, .75 * Math.PI};
    double[] before = state.clone();
    helper.randomPerturbation(conf, state);
    helper.setTorsionHelper(torsions);
    helper.setMcsRotBondIndeces(new int[0]);
    helper.randomPerturbation(conf, state);
    assertArrayEquals(before, state);
    helper.setMcsRotBondIndeces(new int[] {1});
    helper.randomPerturbation(conf, state);
    before[7] = -.75 * Math.PI;
    assertArrayEquals(before, state, EPS);
    helper.setMcsRotBondIndeces(null);
    helper.randomPerturbation(conf, state);
    before[6] = -1.25 * Math.PI;
    assertArrayEquals(before, state, EPS);
    assertEquals(Math.sin(.75 * Math.PI), Math.sin(state[6]), EPS);
    assertEquals(Math.cos(.75 * Math.PI), Math.cos(state[6]), EPS);
    draws.done();
  }

  @Test
  void acceptanceBoundary() {
    double p = Math.exp(-1.0);
    var draws = new Draws(.99, Math.nextDown(p), p);
    var helper = new MCHelper(new BondRotationHelper(molecule("CC")), null, draws);
    assertTrue(helper.accept(0, 1));
    assertTrue(helper.accept(1, 1));
    assertTrue(helper.accept(0, -.0043));
    assertFalse(helper.accept(0, -.0043));
    draws.done();
  }
}
