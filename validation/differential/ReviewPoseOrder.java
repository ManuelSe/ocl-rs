import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.docking.LigandPose;
import com.actelion.research.chem.docking.scoring.AbstractScoringEngine;
import java.util.*;

/** Atom- and bond-labelled methanol permutations. Scoring is checked by ReviewWater. */
public class ReviewPoseOrder {
  private static final double[][] XYZ = {
    {0, 0, 0}, {1.43, 0, 0}, {-.45, 1, 0}, {-.36, -.52, .88}, {-.36, -.52, -.88}, {1.89, .71, .45}
  };

  private static final class Capture extends AbstractScoringEngine {
    Capture() {
      super(new StereoMolecule(), Set.of(), null);
    }

    public void init(LigandPose pose, double zero) {
      candidatePose = pose;
    }

    public void updateState() {}

    public double getFGValue(double[] g) {
      throw new AssertionError();
    }

    public double getScore() {
      throw new AssertionError();
    }

    public Map<String, Double> getContributions() {
      throw new AssertionError();
    }
  }

  private static final Map<String, Integer> counts = new TreeMap<>(), errors = new TreeMap<>();
  private static int cases;

  static void check(String name, boolean ok) {
    if (!ok) errors.merge(name, 1, Integer::sum);
  }

  static int site(StereoMolecule m, int atom) {
    return m.getAtomMapNo(atom) - 1;
  }

  static int edge(StereoMolecule m, int bond) {
    return Math.max(site(m, m.getBondAtom(0, bond)), site(m, m.getBondAtom(1, bond)));
  }

  static short label(int k) {
    return (short) (k == 3 ? -1 : 23 * k);
  }

  static void run(int[] order, int shift, boolean isotope, boolean prepared, boolean named) {
    cases++;
    StereoMolecule m = named ? new Molecule3D(6, 5) : new StereoMolecule();
    if (m instanceof Molecule3D model) model.setCovalentLigand(true);
    int[] atom = new int[6];
    for (int k : order) {
      int a = atom[k] = m.addAtom(k == 0 ? 6 : k == 1 ? 8 : 1);
      if (isotope && k == 2) m.setAtomMass(a, 2);
      m.setAtomMapNo(a, k + 1, k % 2 == 1);
      if (m instanceof Molecule3D model) {
        model.setAtomName(a, "atom" + k);
        model.setPartialCharge(a, k / 10.0);
        model.setAtomFlag(a, Molecule3D.LIGAND, k % 2 == 1);
      }
      m.getAtomCoordinates(a).set(XYZ[k][0], XYZ[k][1], XYZ[k][2]);
    }
    for (int i = 0; i < 5; i++) {
      int k = 1 + (i + shift) % 5;
      m.addBond(atom[k == 5 ? 1 : 0], atom[k], 1);
    }
    if (prepared) m.ensureHelperArrays(Molecule.cHelperCIP);
    int[] old = new int[6], bonds = new int[5];
    int prefix = isotope ? 3 : 2;
    boolean moveAtoms = false, moveBonds = false;
    for (int i = 0; i < 6; i++) {
      old[i] = site(m, i);
      moveAtoms |= (old[i] < prefix) != (i < prefix);
    }
    for (int i = 0; i < 5; i++) {
      bonds[i] = edge(m, i);
      moveBonds |= (bonds[i] < prefix) != (i < prefix - 1);
    }
    String path =
        prepared
            ? "prepared"
            : moveAtoms ? (moveBonds ? "both" : "atoms") : moveBonds ? "bonds" : "stable";
    counts.merge(path, 1, Integer::sum);
    int helpers = m.getHelperArrayStatus();
    var sibling = new Conformer(m);
    var input = sibling.createEnantiomer();
    input.translate(.1, -.2, .3);
    input.setName("pose");
    input.setEnergy(-8.5);
    input.setLikelihood(.125);
    for (int i = 0; i < 5; i++) if (label(bonds[i]) != -1) input.setBondTorsion(i, label(bonds[i]));
    var capture = new Capture();
    var pose = new LigandPose(input, capture, 0);
    var c = pose.getLigConf();
    var sorted = c.getMolecule();
    boolean detached = moveAtoms || moveBonds;
    check("capture", pose == capture.getCandidatePose());
    check("alias", (input != c) == detached && (m != sorted) == detached);
    check(
        "metadata",
        "pose".equals(c.getName())
            && c.getEnergy() == -8.5
            && c.getLikelihood() == .125
            && c.isEnantiomer());
    check("helpers", !detached || m.getHelperArrayStatus() == helpers);
    boolean coords = true, source = true, labels = true, atoms = true;
    for (int i = 0; i < 6; i++) {
      int k = site(sorted, i);
      atoms &=
          sorted.getAtomicNo(i) == (k == 0 ? 6 : k == 1 ? 8 : 1)
              && sorted.getAtomMass(i) == (isotope && k == 2 ? 2 : 0);
      if (named)
        atoms &=
            sorted instanceof Molecule3D model
                && model.isCovalentLigand()
                && ("atom" + k).equals(model.getAtomName(i))
                && model.getPartialCharge(i) == k / 10.0
                && model.isAtomFlag(i, Molecule3D.LIGAND) == (k % 2 == 1);
      double[] p = XYZ[k];
      coords &= c.getX(i) == p[0] + .1 && c.getY(i) == p[1] - .2 && c.getZ(i) == -p[2] + .3;
      source &=
          site(m, i) == old[i]
              && sibling.getX(i) == XYZ[old[i]][0]
              && sibling.getZ(i) == XYZ[old[i]][2];
    }
    for (int i = 0; i < 5; i++) {
      labels &= c.getBondTorsion(i) == label(edge(sorted, i));
      source &= bonds[i] == edge(m, i) && input.getBondTorsion(i) == label(bonds[i]);
    }
    check("atoms", atoms);
    check("coords", coords);
    check("sibling", source);
    check("labels", labels);
    double[] before = pose.getCartState();
    pose.setState(pose.getState());
    double[] after = pose.getCartState();
    for (int i = 0; i < before.length; i++)
      if (!(Math.abs(after[i] - before[i]) < 1e-10)) {
        check("state", false);
        break;
      }
    if (detached) {
      boolean separate = true;
      for (int i = 0; i < 6; i++) c.setX(i, 123);
      for (int i = 0; i < 6; i++) separate &= input.getX(i) == XYZ[old[i]][0] + .1;
      check("edited", separate);
    }
  }

  static void permutations(int[] order, int depth, int occupied) {
    if (depth == order.length) {
      for (int shift = 0; shift < 5; shift++)
        for (boolean isotope : new boolean[] {false, true})
          for (boolean prepared : new boolean[] {false, true})
            for (boolean named : new boolean[] {false, true})
              run(order, shift, isotope, prepared, named);
      return;
    }
    for (int k = 0; k < 6; k++)
      if ((occupied & (1 << k)) == 0) {
        order[depth] = k;
        permutations(order, depth + 1, occupied | (1 << k));
      }
  }

  public static void main(String[] args) {
    permutations(new int[6], 0, 0);
    System.out.println(cases + " " + counts + " " + errors);
    if (cases != 28800 || (args.length == 0 && !errors.isEmpty())) throw new AssertionError();
  }
}
