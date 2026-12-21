import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Coordinates;
import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.Molecule3D;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.docking.DockingEngine;
import com.actelion.research.chem.docking.DockingEngine.DockingResult;
import com.actelion.research.chem.docking.LigandPose;
import com.actelion.research.chem.docking.scoring.*;
import com.actelion.research.chem.forcefield.AbstractForceField;
import com.actelion.research.chem.io.pdb.calc.MoleculeGrid;
import com.actelion.research.chem.potentialenergy.PositionConstraint;
import java.util.*;
import org.junit.jupiter.api.Test;

class DockRankingAuditTest {
  private static Molecule3D methane(double x, double y) {
    var m = new Molecule3D();
    m.addAtom(6);
    m.getAtomCoordinates(0).set(x, y, 0);
    for (int a : new int[]{-1, 1})
      for (int b : new int[]{-1, 1}) {
        int h = m.addAtom(1);
        m.getAtomCoordinates(h).set(x + a * .625, y + b * .625, a * b * .625);
        m.addBond(0, h, 1);
      }
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static AbstractScoringEngine engine(boolean plp, double y, double e0) {
    var rec = methane(5, y);
    var lig = methane(0, y);
    var grid = new MoleculeGrid(lig, .5, new Coordinates(10, 10, 10));
    var atoms = new HashSet<Integer>();
    DockingEngine.getBindingSiteAtoms(rec, atoms, grid, plp);
    assertEquals(plp ? Set.of(0, 1, 2, 3, 4) : Set.of(0), atoms);
    AbstractScoringEngine engine = plp ? new ChemPLP(rec, atoms, grid)
        : new IdoScore(rec, atoms, DockingEngine.getReceptorAtomTypes(rec), grid);
    var p = new LigandPose(new Conformer(lig), engine, e0);
    assertSame(p, engine.getCandidatePose());
    return engine;
  }

  private static void place(LigandPose p, double distance) {
    p.setState(new double[]{5 - distance, 0, 0, 0, 0, 0});
    assertEquals(5 - distance, p.getCartState()[0], 1e-14);
  }

  @Test
  void fixedScoresAndRanking() {
    var e = (ChemPLP) engine(true, 2, 0);
    var p = e.getCandidatePose();
    place(p, 7);
    double baseline = p.getScore();
    var results = new ArrayList<DockingResult>();
    for (double[] point : new double[][]{{7, 0}, {1.7, 10}, {5, -.2}, {4, -.4}, {3.5, -.2}, {16, 500}}) {
      double r = point[0], energy = point[1];
      place(p, r);
      double bump = r == 16 ? 500 : 0;
      assertEquals(bump, e.getBumpTerm());
      assertEquals(energy, p.getFGValue(new double[6]), 1e-12);
      assertEquals(energy, e.getScoreOrig(), 1e-12);
      assertEquals(energy, p.getScore() - baseline, 1e-12);
      var c = p.getContributions();
      assertEquals(Set.of("PLP", "HBOND", "METAL", "STRAIN"), c.keySet());
      assertEquals(energy - bump, c.get("PLP"), 1e-12);
      for (String key : List.of("HBOND", "METAL", "STRAIN")) assertEquals(0., c.get(key));
      var result = new DockingResult(methane(0, 2), p.getLigConf().toMolecule(), p.getScore(), c);
      var copy = DockingResult.decode(result.encode());
      assertEquals(result.getScore(), copy.getScore());
      assertEquals(c, copy.getContributions());
      assertEquals(result.getPose().getIDCode(), copy.getPose().getIDCode());
      results.add(result);
    }
    var order = List.copyOf(results);
    assertEquals(0, results.get(2).compareTo(results.get(4)));
    Collections.sort(results);
    assertEquals(List.of(order.get(3), order.get(2), order.get(4), order.get(0),
        order.get(1), order.get(5)), results);
  }

  @Test
  void strainAndRankingAreDistinct() {
    var low = (ChemPLP) engine(true, 0, 0);
    var high = (ChemPLP) engine(true, 0, -20);
    var p = high.getCandidatePose();
    double delta = -.2 - low.getScore();
    assertTrue(delta > 0 && delta < 1);
    assertEquals(10 + delta, p.getContributions().get("STRAIN"), 1e-12);
    assertEquals(9.8 + delta, high.getScoreOrig(), 1e-12);
    assertEquals(19.8 + delta, p.getFGValue(new double[6]), 1e-12);
    assertEquals(-10.2, p.getScore(), 1e-12);
  }

  @Test
  void idoContactAndBump() {
    for (double y : new double[]{0, 2}) {
      var e = engine(false, y, 0);
      var p = e.getCandidatePose();
      assertNull(p.getContributions());
      double contact = p.getScore();
      assertTrue(contact < 0);
      place(p, 1.7);
      assertTrue(p.getScore() > 0);
      place(p, 7);
      assertEquals(0, p.getScore());
      place(p, 16);
      assertEquals(500, p.getScore());
      place(p, 5);
      assertEquals(contact, p.getFGValue(new double[6]), 1e-12);
      assertEquals(contact, p.getScore());
    }
  }

  @Test
  void cartesianControl() {
    var e = engine(true, 2, 0);
    var p = e.getCandidatePose();
    place(p, 4);
    e.updateState();
    assertEquals(6, p.getState().length);
    assertEquals(15, p.getCartState().length);
    assertEquals(-.4, p.getFGValue(new double[6]), 1e-12);
  }

  @Test
  void idoStateDiscrepancy() {
    var e = engine(false, 2, 0);
    var p = e.getCandidatePose();
    place(p, 4);
    double[] cart = p.getCartState();
    assertEquals(15, cart.length);
    double score = p.getScore();
    if (AbstractForceField.class.desiredAssertionStatus())
      assertThrows(AssertionError.class, e::updateState);
    else
      assertThrows(ArrayIndexOutOfBoundsException.class, e::updateState);
    assertArrayEquals(cart, p.getCartState());
    assertEquals(score, p.getFGValue(new double[6]), 1e-12);
  }

  private static double derivative(LigandPose p, int axis, double h) {
    var saved = p.getState();
    var s = saved.clone();
    s[axis] += h;
    p.setState(s);
    double plus = p.getFGValue(new double[6]);
    s[axis] -= 2*h;
    p.setState(s);
    double minus = p.getFGValue(new double[6]);
    p.setState(saved);
    return (plus - minus) / (2*h);
  }

  @Test
  void rotationControl() {
    linearPotential(0);
  }

  private static void linearPotential(double offset) {
    var e = engine(true, offset, 0);
    var p = e.getCandidatePose();
    // A linear test potential on one H gives nonzero torque about carbon.
    e.addConstraint(g -> {
      g[3] += 1;
      return p.getLigConf().getX(1);
    });
    for (double angle : new double[]{0, .3}) {
      p.setState(new double[]{0, 0, 0, .1, -.2, angle});
      double[] g = new double[6];
      p.getFGValue(g);
      assertTrue(Math.abs(g[5]) > .1);
      for (int i = 0; i < 6; i++) assertEquals(derivative(p, i, 1e-5), g[i], 1e-8);
    }
  }

  @Test
  void rotationPivotDiscrepancy() {
    for (boolean plp : new boolean[]{true, false}) {
      var p = engine(plp, 2, 0).getCandidatePose();
      double[] g = new double[6];
      p.getFGValue(g);
      if (plp) assertEquals(-.4, g[0], 1e-12);
      assertTrue(Math.abs(g[0]) > .1);
      for (double h : new double[]{1e-5, 1e-6}) assertEquals(0, derivative(p, 5, h), 1e-8);
      assertEquals(-2*g[0], g[5], 1e-12);
    }
  }

  @Test
  void positionControl() {
    var e = engine(true, 0, 0);
    var p = e.getCandidatePose();
    p.addPositionalConstraints(.5);
    place(p, 4);
    assertEquals(6.25 - .4, p.getFGValue(new double[6]), 1e-12);
    assertEquals(25, derivative(p, 0, 1e-5), 1e-8);
    p.removeConstraints();
    assertEquals(-.4, p.getFGValue(new double[6]), 1e-12);
  }

  @Test
  void positionGradientDiscrepancy() {
    var p = engine(true, 0, 0).getCandidatePose();
    p.addPositionalConstraints(.5);
    place(p, 4);
    var gradient = new double[6];
    p.getFGValue(gradient);
    assertEquals(.5, gradient[0], 1e-12);
    for (int atom : new int[]{0, 1})
      for (double k : new double[]{1, 50}) {
        var c = new Conformer(methane(0, 0));
        var term = new PositionConstraint(c, atom, k, .5);
        var g = new double[15];
        Arrays.fill(g, 2);
        var expected = g.clone();
        assertEquals(0, term.getFGValue(g));
        assertArrayEquals(expected, g);
        c.getCoordinates(atom).add(0, -.6, .8);
        assertEquals(.125*k, term.getFGValue(g), 1e-12);
        expected[atom+1] -= .3;
        expected[atom+2] += .4;
        assertArrayEquals(expected, g, 1e-12);
      }
  }
}
