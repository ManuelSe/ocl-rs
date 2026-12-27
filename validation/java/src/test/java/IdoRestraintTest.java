import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.docking.*;
import com.actelion.research.chem.docking.scoring.*;
import com.actelion.research.chem.docking.scoring.idoscore.StrainTerm;
import com.actelion.research.chem.io.pdb.calc.MoleculeGrid;
import com.actelion.research.chem.potentialenergy.PositionConstraint;
import java.util.*;
import org.junit.jupiter.api.Test;

class IdoRestraintTest {
  // docking-008
  private static final boolean PIN = true;

  private static StereoMolecule methane() {
    var m = new StereoMolecule();
    m.addAtom(6);
    for (int i : new int[] {1, -1})
      for (int j : new int[] {1, -1}) {
        int h = m.addAtom(1);
        m.addBond(0, h, 1);
        m.getAtomCoordinates(h).set(.625 * i, .625 * j, .625 * i * j);
      }
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static AbstractScoringEngine engine(boolean plp) {
    var rec = new Molecule3D(methane());
    var grid = new MoleculeGrid(rec, .5, new Coordinates(10, 10, 10));
    return plp
        ? new ChemPLP(rec, Set.of(), grid)
        : new IdoScore(rec, Set.of(), DockingEngine.getReceptorAtomTypes(rec), grid);
  }

  private static void move(LigandPose p, double x) {
    p.setState(new double[] {x, 0, 0, 0, 0, 0});
  }

  private static double energy(LigandPose p, double x) {
    move(p, x);
    return p.getFGValue(new double[6]);
  }

  private static void check(boolean plp) {
    var engine = engine(plp);
    var p = new LigandPose(new Conformer(methane()), engine, 1000);
    assertSame(p, engine.getCandidatePose());
    assertEquals(5, engine.getReceptorConf().getMolecule().getAllAtoms());
    double ranking = engine.getScore();
    if (!plp) assertEquals(0, ranking);
    // Atom zero and a unit spring isolate application from the older gradient correction.
    p.addConstraint(new PositionConstraint(p.getLigConf(), 0, 1, 1));
    for (double x : new double[] {-.5, 0, .5, 1, -2, 2}) {
      move(p, x);
      double[] g = new double[6];
      double penalty = (PIN && !plp) ? 0 : Math.max(0, Math.abs(x) - 1);
      assertEquals(.5 * penalty * penalty, p.getFGValue(g), 1e-12);
      assertEquals(Math.copySign(penalty, x), g[0], 1e-12);
      assertEquals(ranking, engine.getScore(), 1e-8);
      assertEquals(ranking, p.getScore(), 1e-8);
      if (Math.abs(x) > 1) {
        double h = 1e-5;
        assertEquals(g[0], (energy(p, x + h) - energy(p, x - h)) / (2 * h), 1e-9);
      }
    }
    p.removeConstraints();
    assertEquals(0, energy(p, 0));
    p.addPositionalConstraints(.5);
    move(p, 1.5);
    assertEquals(PIN && !plp ? 0 : 25, engine.getFGValue(new double[15]), 1e-12);
    assertEquals(ranking, engine.getScore(), 1e-8);
    // A fresh initialization must detach constraints referring to the prior conformer.
    var replacement = new LigandPose(new Conformer(methane()), engine, 1000);
    assertSame(replacement, engine.getCandidatePose());
    assertEquals(0, engine.getFGValue(new double[15]), 1e-12);
  }

  @Test
  void idoAppliesConstraints() {
    check(false);
    // Two terms must accumulate alongside an active strain penalty.
    var e = (IdoScore) engine(false);
    var p = new LigandPose(new Conformer(methane()), e, -1000);
    double[] g = new double[15];
    double baseline = e.getFGValue(g);
    assertTrue(baseline > 900);
    double ranking = e.getScore();
    for (int i : new int[] {0, 7}) {
      e.addConstraint(
          gradient -> {
            gradient[i] += 3;
            return i + 2;
          });
      if (!PIN) g[i] += 3;
    }
    double[] actual = new double[15];
    assertEquals(baseline + (PIN ? 0 : 11), e.getFGValue(actual), 1e-12);
    assertArrayEquals(g, actual, 1e-12);
    assertEquals(ranking, e.getScore(), 1e-12);
    p.removeConstraints();
    assertEquals(baseline, e.getFGValue(new double[15]), 1e-12);
  }

  @Test
  void plpAppliesConstraints() {
    check(true);
  }

  @Test
  void emptySiteAndReinitialization() {
    var e = (IdoScore) engine(false);
    var p = new LigandPose(new Conformer(methane()), e, 1000);
    double[] g = new double[15];
    Arrays.fill(g, 1);
    double[] before = g.clone();
    assertEquals(0, e.getStrain(g));
    assertArrayEquals(before, g);
    assertEquals(0, e.getFGValue(new double[15]));
    assertNull(e.getContributions());
    e.addConstraint(
        gradient -> {
          gradient[0] += 1;
          return 17;
        });
    e.removeConstraints();
    assertEquals(0, e.getFGValue(new double[15]));
    e.init(p, 1000);
    assertEquals(0, e.getScore());
    var m = new SmilesParser().parseMolecule("CCCC");
    m.ensureHelperArrays(Molecule.cHelperCIP);
    int atoms = m.getAllAtoms(), bonds = m.getAllBonds();
    var term = new StrainTerm(m);
    term.init();
    assertEquals(atoms, m.getAllAtoms());
    assertEquals(bonds, m.getAllBonds());
  }
}
