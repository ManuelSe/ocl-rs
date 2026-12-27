import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.docking.*;
import com.actelion.research.chem.docking.scoring.ChemPLP;
import com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94;
import com.actelion.research.chem.io.pdb.calc.MoleculeGrid;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

class DockingStrainTest {
  private static final boolean PIN = true;

  private static class Fixture {
    final StereoMolecule mol;
    final double minimum;
    final LigandPose pose;
    final ChemPLP plp;

    Fixture(boolean withReceptor) {
      var input = new SmilesParser().parseMolecule("CCCC");
      mol = new ConformerGenerator(12345L, null, false).getOneConformer(input).toMolecule(null);
      mol.ensureHelperArrays(Molecule.cHelperCIP);
      minimum = DockingEngine.calculateMinConformerEnergy(mol);
      var grid = new MoleculeGrid(mol,.5,new Coordinates(12,12,12));
      var receptor = new Molecule3D();
      var site = new HashSet<Integer>();
      if (withReceptor) {
        int c = receptor.addAtom(6);
        receptor.getAtomCoordinates(c).set(5,0,0);
        for (int i : new int[]{-1,1}) for (int j : new int[]{-1,1}) {
          int h = receptor.addAtom(1);
          receptor.getAtomCoordinates(h).set(5+.625*i,.625*j,.625*i*j);
          receptor.addBond(c,h,1);
        }
        receptor.ensureHelperArrays(Molecule.cHelperCIP);
        DockingEngine.getBindingSiteAtoms(receptor,site,grid,true);
        assertEquals(5,site.size());
      }
      plp = new ChemPLP(receptor,site,grid);
      pose = new LigandPose(new Conformer(mol),plp,minimum);
    }

    double strain() {
      // Evaluate the current Cartesian vector on a fresh field.
      var copy = new StereoMolecule(mol);
      copy.ensureHelperArrays(Molecule.cHelperCIP);
      var options = new HashMap<String,Object>();
      options.put("dielectric constant",80.0);
      var ff = new ForceFieldMMFF94(copy,ForceFieldMMFF94.MMFF94SPLUS,options);
      ff.setState(pose.getCartState());
      return Math.max(0,ff.getTotalEnergy()-minimum-10);
    }

    void twist(double radians) {
      var state = pose.getState();
      assertEquals(7,state.length);
      state[6] = radians;
      pose.setState(state);
    }
  }

  private static LigandPose chlorine() {
    var m = new SmilesParser().parseMolecule("ClCl");
    m.getAtomCoordinates(0).set(0,0,0);
    m.getAtomCoordinates(1).set(2.02,0,0);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var grid = new MoleculeGrid(m,.5,new Coordinates(12,12,12));
    return new LigandPose(new Conformer(m),new ChemPLP(new Molecule3D(),Set.of(),grid),0);
  }

  private static double stretch(double delta) {
    // Cl-Cl parameters from the independent defaults panel.
    double k = .5*143.9325*3.1994717960125834;
    return k*(delta*delta-2*Math.pow(delta,3)+7*Math.pow(delta,4)/3);
  }

  @Test void chlorineControl() {
    var pose = chlorine();
    for (double delta : new double[]{0,.05,.4,-.3,0}) {
      pose.getLigConf().getCoordinates(1).x = 2.02+delta;
      double energy = stretch(delta);
      assertEquals(-Math.min(energy,10),pose.getScore(),1e-10);
      assertEquals(Math.max(0,energy-10),pose.getContributions().get("STRAIN"),1e-10);
    }
  }

  @Test void stretchedBond() {
    var pose = chlorine();
    var conformer = pose.getLigConf();
    conformer.getCoordinates(1).x = 2.42;
    assertEquals(PIN ? 0 : stretch(.4)-10,pose.getContributions().get("STRAIN"),1e-10);
    assertEquals(2.02,conformer.getMolecule().getAtomX(1));
    assertEquals(2.42,conformer.getX(1));
    assertEquals(-10,pose.getScore(),1e-10);
    assertEquals(stretch(.4)-10,pose.getContributions().get("STRAIN"),1e-10);
  }

  @Test void reportOrder() {
    for (boolean withReceptor : new boolean[]{false,true}) {
      var f = new Fixture(withReceptor);
      double initial = f.strain();
      assertEquals(0,initial);
      f.twist(0);
      double expected = f.strain();
      assertTrue(expected > 1);
      var before = new Conformer(f.mol);
      var direct = f.pose.getContributions();
      for (int i=0; i<f.mol.getAllAtoms(); i++)
        assertEquals(0,before.getCoordinates(i).distance(f.mol.getAtomCoordinates(i)));
      assertEquals(PIN ? initial : expected,direct.get("STRAIN"),1e-8);
      assertEquals(direct,f.plp.getContributions());
      f.pose.getScore();
      var later = f.pose.getContributions();
      assertEquals(expected,later.get("STRAIN"),1e-8);
      for (String key : List.of("PLP","HBOND","METAL"))
        assertEquals(direct.get(key),later.get(key));
      f.twist(Math.PI);
      assertEquals(0,f.strain());
      assertEquals(PIN ? expected : 0,f.pose.getContributions().get("STRAIN"),1e-8);
    }
  }

  @Test void scoreFirst() {
    var f = new Fixture(false);
    for (int i=-12; i<=12; i++) {
      f.twist(i*Math.PI/12);
      double[] state = f.pose.getCartState();
      double expected = f.strain();
      double score = f.pose.getScore();
      var report = f.pose.getContributions();
      assertEquals(expected,report.get("STRAIN"),1e-8);
      assertEquals(expected,f.plp.getScoreOrig(),1e-8);
      assertEquals(0,report.get("PLP"));
      if (expected > 0) assertEquals(-10,score,1e-8);
      assertArrayEquals(state,f.pose.getCartState());
    }
  }
}
