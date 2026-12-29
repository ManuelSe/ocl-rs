import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.docking.*;
import com.actelion.research.chem.docking.scoring.*;
import com.actelion.research.chem.docking.scoring.plp.REPTerm;
import com.actelion.research.chem.io.pdb.calc.MoleculeGrid;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class DockCartesianTest {
  private static final boolean PIN = true;
  private static final double K = 143.9325 * 3.1994717960125834 / 2;

  // Isolated Cl-Cl. Only MMFF stretch remains.
  private static double energy(double x) {
    return K * x * x * (1 - 2*x + 7*x*x/3);
  }

  private static double slope(double x) {
    return K * x * (2 - 6*x + 28*x*x/3);
  }

  private static StereoMolecule pair() {
    var m = new SmilesParser().parseMolecule("ClCl");
    m.getAtomCoordinates(0).set(0, 0, 0);
    m.getAtomCoordinates(1).set(2.02, 0, 0);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static MoleculeGrid grid(StereoMolecule m) {
    return new MoleculeGrid(m, .5, new Coordinates(12, 12, 12));
  }

  private static AbstractScoringEngine empty(boolean plp, StereoMolecule m) {
    var rec = new Molecule3D();
    return plp ? new ChemPLP(rec, Set.of(), grid(m))
               : new IdoScore(rec, Set.of(), new int[0], grid(m));
  }

  private static double difference(AbstractScoringEngine engine, int atom, double h) {
    var c = engine.getCandidatePose().getLigConf();
    double x = c.getX(atom);
    try {
      c.setX(atom, x+h);
      double high = engine.getFGValue(new double[3*c.getSize()]);
      c.setX(atom, x-h);
      double low = engine.getFGValue(new double[3*c.getSize()]);
      return (high - low) / (2*h);
    } finally {
      c.setX(atom, x);
    }
  }

  private static void stretch(boolean plp, double x, double factor) {
    var mol = pair();
    var engine = empty(plp, mol);
    var p = new LigandPose(new Conformer(mol), engine, 0);
    p.getLigConf().setX(1, 2.02 + x);
    double e = energy(x);
    boolean active = e > (plp ? 10 : 20);
    double expected = active ? slope(x) : 0;
    double[] g = {2,3,5,7,11,13};
    assertEquals(active ? e : 0, engine.getFGValue(g), 1e-10);
    for (double h : new double[]{1e-5, 1e-6}) {
      assertEquals(expected, difference(engine, 1, h), 4e-6);
      assertEquals(-expected, difference(engine, 0, h), 4e-6);
    }
    double reported = (PIN ? factor : 1) * expected;
    assertArrayEquals(new double[]{2-reported,3,5,7+reported,11,13}, g, 1e-9);
    assertEquals(2.02, mol.getAtomX(1));
    assertEquals(2.02+x, p.getLigConf().getX(1));
  }

  @Test
  void belowCutoff() {
    for (boolean plp : new boolean[]{true,false})
      for (double x : new double[]{0, .05, -.1, .2}) stretch(plp,x,0);
  }

  private static void competingContact() {
    var m = pair();
    var r = new Molecule3D();
    r.addAtom(6);
    r.getAtomCoordinates(0).set(-1.94, 0, 0);
    for (int i : new int[]{1,-1}) for (int j : new int[]{1,-1}) {
      int h = r.addAtom(1);
      r.addBond(0,h,Molecule.cBondTypeSingle);
      r.getAtomCoordinates(h).set(-1.94+i*.625, j*.625, i*j*.625);
    }
    r.ensureHelperArrays(Molecule.cHelperCIP);
    var plp = new ChemPLP(r, Set.of(0), grid(m));
    var pose = new LigandPose(new Conformer(m), plp, 0);
    pose.getLigConf().setX(1, 1.72);
    double[] g = new double[6];
    // C at -1.94, chlorine atoms at 0 and 1.72. The second contact is on the plateau.
    assertEquals(20*(3.4-1.94)/3.4 - .4 + energy(-.3), plp.getFGValue(g), 1e-10);
    double actual = difference(plp,0,1e-6);
    assertEquals(-20/3.4 - slope(-.3), actual, 1e-6);
    assertTrue(actual > 0);
    assertEquals(-20/3.4 - slope(-.3)*(PIN ? .01 : 1), g[0], 1e-9);
    assertEquals(PIN, g[0] < 0);
    assertEquals(-20/3.4, g[0] + g[3], 1e-9);
  }

  private static void torsions() {
    var input = new SmilesParser().parseMolecule("CCCC");
    var m = new ConformerGenerator(12345L,null,false).getOneConformer(input).toMolecule(null);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var e = new ChemPLP(new Molecule3D(), Set.of(), grid(m));
    var pose = new LigandPose(new Conformer(m),e,DockingEngine.calculateMinConformerEnergy(m));
    var state = pose.getState();
    assertEquals(7,state.length);
    for (double t : new double[]{-.38,-.24,-.17,-.11,-.05,0,.05,.11,.17,.24,.38}) {
      state[6]=t;
      pose.setState(state);
      var c = pose.getLigConf();
      double[] grad = new double[3*c.getSize()];
      assertTrue(e.getFGValue(grad) > 10);
      double h = 1e-6;
      state[6] = t+h;
      pose.setState(state);
      double high = e.getFGValue(new double[grad.length]);
      double[] plus = pose.getCartState();
      state[6] = t-h;
      pose.setState(state);
      double low = e.getFGValue(new double[grad.length]);
      double[] minus = pose.getCartState();
      double numerical = (high - low)/(2*h);
      double projected = 0;
      for (int i=0;i<grad.length;i++)
        projected += grad[i]*(plus[i]-minus[i])/(2*h);
      assertTrue(Math.abs(numerical) > .1);
      assertEquals(numerical*(PIN ? .1 : 1), projected, 1e-6);
    }
  }

  @Test
  void strainDerivative() {
    // All factors below are based on the isolated pair and signed maximum.
    for (boolean plp : new boolean[]{true,false}) {
      stretch(plp,.32,.1);
      stretch(plp,.45,.01);
      stretch(plp,.50,.01);
      stretch(plp,-.3,.01);
      stretch(plp,.97,.005);
    }
    competingContact();
    torsions();
  }

  @Test
  void reuseAndReset() {
    var m = pair();
    var e = new ChemPLP(new Molecule3D(), Set.of(), grid(m));
    var p = new LigandPose(new Conformer(m), e, 0);
    p.getLigConf().setX(1,2.52);
    e.updateState();
    assertEquals(energy(.5), e.getFGValue(new double[6]), 1e-10);
    e.addConstraint(g -> {g[5] += 1; return 29;});
    assertEquals(29 + energy(.5), e.getFGValue(new double[6]), 1e-10);
    e.init(p, energy(.5));
    assertSame(p,e.getCandidatePose());
    assertEquals(0,e.getFGValue(new double[6]));
    AbstractScoringEngine generic = e;
    generic.init(p,0);
    assertEquals(energy(.5), generic.getFGValue(new double[6]), 1e-10);
    assertEquals(0, generic.getContributions().get("PLP"));
    assertEquals(-10, e.getScore(), 1e-10);
    assertEquals(energy(.5)-10, generic.getContributions().get("STRAIN"), 1e-10);
  }

  @Test
  void repulsionSegments() {
    var lig = new Conformer(pair());
    var rec = new Conformer(pair());
    var term = REPTerm.create(rec, lig, 0, 1);
    for (double r : new double[]{.125,1.9,3.19,3.2,3.21,4,4.99,5,5.01,8}) {
      for (int sign : new int[]{-1,1}) {
        boolean knot = r==3.2 || r==5;
        double x = knot ? sign*r : sign*r*2/3;
        double y = knot ? 0 : r*2/3;
        double z = knot ? 0 : r/3;
        lig.getCoordinates(1).set(x,y,z);
        double slope = r<3.2 ? (.05-20)/3.2 : r<=5 ? -.05/1.8 : 0;
        double value = r<3.2 ? 20*(1-r/3.2)+.05*r/3.2 : r<=5 ? .05*(5-r)/1.8 : 0;
        double[] g = {1,2,3,4,5,6};
        assertEquals(value, term.getFGValue(g), 1e-12);
        assertArrayEquals(new double[]{1,2,3,4+slope*x/r,5+slope*y/r,6+slope*z/r}, g, 1e-12);
        if (!knot) {
          lig.setX(1,x+1e-5);
          double high = term.getFGValue(new double[6]);
          lig.setX(1,x-1e-5);
          double low = term.getFGValue(new double[6]);
          assertEquals(g[3]-4,(high-low)/2e-5,1e-7);
        }
      }
    }
  }
}
