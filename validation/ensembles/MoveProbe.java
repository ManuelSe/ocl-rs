import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.docking.DockingEngine;
import com.actelion.research.chem.docking.LigandPose;
import com.actelion.research.chem.docking.scoring.ChemPLP;
import com.actelion.research.chem.io.pdb.calc.MoleculeGrid;
import com.actelion.research.chem.optimization.MCHelper;
import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.util.HashSet;
import java.util.Random;

/** Emits one rigid move, one restricted torsion move and one similarity decision per block. */
public class MoveProbe {
  private static void addH(StereoMolecule m, int carbon, double x, double y, double z) {
    int h = m.addAtom(1);
    m.addBond(carbon,h,1);
    m.getAtomCoordinates(h).set(x,y,z);
  }

  static StereoMolecule ethane() {
    var m = new StereoMolecule();
    m.addBond(m.addAtom(6),m.addAtom(6),1);
    for (int c=0; c<2; c++) {
      int sign = 2*c-1;
      m.getAtomCoordinates(c).set(0,sign*.77,0);
      for (int j=0; j<3; j++) {
        double a = (2*j+c)*Math.PI/3;
        double radial = 1.09*Math.sqrt(8)/3;
        addH(m,c,radial*Math.cos(a),sign*(.77+1.09/3),radial*Math.sin(a));
      }
    }
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  static ChemPLP scoring(StereoMolecule ligand) {
    var r = new Molecule3D();
    r.addAtom(6);
    r.getAtomCoordinates(0).set(5,0,0);
    for (int i : new int[]{-1,1}) for (int j : new int[]{-1,1})
      addH(r,0,5+.625*i,.625*j,.625*i*j);
    r.ensureHelperArrays(Molecule.cHelperCIP);
    var grid = new MoleculeGrid(ligand,.5,new Coordinates(12,12,12));
    var site = new HashSet<Integer>();
    DockingEngine.getBindingSiteAtoms(r,site,grid,true);
    if (site.size()!=5) throw new AssertionError("binding site");
    return new ChemPLP(r,site,grid);
  }

  public static void main(String[] args) throws Exception {
    var ligand = ethane();
    var engine = scoring(ligand);
    var pentane = new SmilesParser().parseMolecule("CCCCC");
    pentane.ensureHelperArrays(Molecule.cHelperCIP);
    var rotors = new BondRotationHelper(pentane);
    if (rotors.getRotatableBonds().length!=2) throw new AssertionError("rotors");
    var conf = new Conformer(pentane);
    var input = new BufferedReader(new InputStreamReader(System.in));
    long saved = LigandPose.SEED;
    try {
      for (String line; (line=input.readLine())!=null;) {
        long seed = Long.parseLong(line);
        LigandPose.SEED = seed;
        var pose = new LigandPose(new Conformer(ligand),engine,0);
        if (pose.getState().length!=6) throw new AssertionError("unexpected torsion");
        pose.randomPerturbation();
        var row = new StringBuilder(line);
        for (double value : pose.getState()) row.append(' ').append(value);
        for (double value : pose.getCartState()) row.append(' ').append(value);
        row.append(' ').append(pose.getContributions().get("PLP"));
        var state = new double[8];
        new MCHelper(rotors,new int[]{0,1},new Random(seed)).randomPerturbation(conf,state);
        row.append(' ').append(state[6]).append(' ').append(state[7]);
        boolean accepted = new MCHelper(rotors,null,new Random(seed)).accept(0,-.0043);
        System.out.println(row.append(' ').append(accepted ? 1 : 0));
      }
    } finally {
      LigandPose.SEED = saved;
    }
  }
}
