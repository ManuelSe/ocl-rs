import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.docking.DockingEngine;
import com.actelion.research.chem.docking.LigandPose;
import com.actelion.research.chem.docking.scoring.ChemPLP;
import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.util.Arrays;
import java.util.Random;

/** Replay synthetic wells through the engine's actual acceptance loop. */
public class PoseAcceptance {
  private static StereoMolecule shell() {
    var r = new StereoMolecule();
    for (int x = -5; x <= 5; x += 5)
      for (int y = -5; y <= 5; y += 5)
        for (int z = -5; z <= 5; z += 5) {
          if (x == 0 && y == 0 && z == 0) continue;
          int c = r.addAtom(6);
          r.getAtomCoordinates(c).set(x, y, z);
          for (int a : new int[]{-1, 1})
            for (int b : new int[]{-1, 1}) {
              int h = r.addAtom(1);
              r.getAtomCoordinates(h).set(x + .625 * a, y + .625 * b, z + .625 * a * b);
              r.addBond(c, h, 1);
            }
        }
    r.ensureHelperArrays(Molecule.cHelperCIP);
    r.translate(11, -8, 3);
    return r;
  }

  private static StereoMolecule reference() {
    var m = new SmilesParser().parseMolecule("CCCC");
    m.getAtomCoordinates(0).set(-1.28, -1.45, 0);
    m.getAtomCoordinates(1).set(-.77, 0, 0);
    m.getAtomCoordinates(2).set(.77, 0, 0);
    m.getAtomCoordinates(3).set(1.28, -.725, 1.25);
    m.translate(11, -8, 3);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  static final class Wells extends LigandPose {
    int step;
    boolean relax;
    double[] energies;
    StringBuilder events;

    Wells(StereoMolecule mol, ChemPLP scorer) {
      super(new Conformer(mol), scorer, 0);
    }

    void reset(double[] values, boolean relax) {
      this.relax = relax;
      step = 0;
      energies = values;
      events = new StringBuilder();
      double[] start = new double[6];
      if (relax) start[1] = 2.0;
      super.setState(start);
    }

    private int mark(String kind) {
      double x = getState()[0];
      if (x != Math.rint(x)) throw new AssertionError(x);
      if (!relax) {
        events.append(' ').append(kind).append((int)x);
      } else if (!kind.equals("F") && !kind.equals("S")) {
        double y = getState()[1];
        if (Math.abs(y) < 1e-9) events.append(' ').append(kind).append((int)x).append('m');
        else if (y == 2) events.append(' ').append(kind).append((int)x).append('u');
        else throw new AssertionError(y);
      }
      return (int)x;
    }

    @Override public void randomPerturbation() {
      mark("P");
      double[] state = getState();
      state[0] = ++step;
      if (relax) state[1] = 2.0;
      super.setState(state);
    }

    @Override public void setState(double[] state) {
      super.setState(state);
      mark("S");
    }

    @Override public double getFGValue(double[] gradient) {
      Arrays.fill(gradient, 0);
      double y = getState()[1];
      gradient[1] = y;
      return energies[mark("F")] + y*y/2;
    }

    @Override public void removeConstraints() {
      mark("C");
      super.removeConstraints();
    }

    @Override public double getScore() {
      return 1000 + mark("R");
    }
  }

  public static void main(String[] args) throws Exception {
    var search = DockingEngine.class.getDeclaredMethod("mcSearch", LigandPose.class, int.class);
    var stream = DockingEngine.class.getDeclaredField("random");
    search.setAccessible(true);
    stream.setAccessible(true);
    var ligand = MoveProbe.ethane();
    var pose = new Wells(ligand, MoveProbe.scoring(ligand));
    var engine = new DockingEngine(shell(), reference(), 5, 1, 12,
        DockingEngine.ScoringFunction.CHEMPLP);
    var random = (Random)stream.get(engine);
    try (var reader = new BufferedReader(new InputStreamReader(System.in))) {
      for (String line; (line = reader.readLine()) != null; ) {
        String[] inputs = line.split(" ");
        random.setSeed(Long.parseLong(inputs[0]));
        double[] energies = Arrays.stream(inputs, 1, inputs.length)
            .mapToDouble(Double::parseDouble).toArray();
        pose.reset(energies, args.length > 0);
        double score = (double)search.invoke(engine, pose, energies.length-1);
        System.out.println(inputs[0] + pose.events + " " + score + " " + random.nextDouble());
      }
    }
  }
}
