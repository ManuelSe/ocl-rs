import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.docking.*;
import com.actelion.research.chem.docking.scoring.*;
import com.actelion.research.chem.forcefield.mmff.*;
import com.actelion.research.chem.io.pdb.calc.MoleculeGrid;
import com.actelion.research.chem.potentialenergy.PositionConstraint;
import java.util.*;

/** Check MMFF input order and docking derivatives against water geometry. */
public class ReviewWater {
  static final Map<String, Integer> errors = new TreeMap<>();
  static int fields, poses;

  static void check(String name, boolean ok) {
    if (!ok) errors.merge(name, 1, Integer::sum);
  }

  static StereoMolecule water(int o, int direction, int prep) {
    var m = new StereoMolecule();
    for (int i = 0; i < 3; i++) m.addAtom(i == o ? 8 : 1);
    int x = (o + direction) % 3, y = (o + 3 - direction) % 3;
    m.addBond(o, x, 1);
    m.addBond(o, y, 1);
    m.getAtomCoordinates(x).set(1.0, 0, 0);
    m.getAtomCoordinates(y).set(0, 1.0, 0);
    if (prep != 0) m.ensureHelperArrays(prep);
    return m;
  }

  static double[] coords(StereoMolecule m) {
    double[] p = new double[9];
    for (int i = 0; i < 3; i++) {
      p[i * 3] = m.getAtomX(i);
      p[i * 3 + 1] = m.getAtomY(i);
      p[i * 3 + 2] = m.getAtomZ(i);
    }
    return p;
  }

  static double stretch(double r) {
    double x = r - .969;
    return 143.9325 * 7.880 * x * x * (.5 - x + 7 * x * x / 6);
  }

  static double energy(double[] xyz) {
    double uv = 0, uu = 0, vv = 0;
    for (int i = 0; i < 3; i++) {
      double u = xyz[3 + i] - xyz[i], v = xyz[6 + i] - xyz[i];
      uv += u * v;
      uu += u * u;
      vv += v * v;
    }
    double r = Math.sqrt(uu), s = Math.sqrt(vv);
    double a = Math.acos(uv / (r * s)) - Math.toRadians(103.978);
    return stretch(r)
        + stretch(s)
        + 143.9325
            * (.658 * .5 * a * a * (1 - .006981317 * Math.toDegrees(a))
                + .210 * a * (r + s - 1.938));
  }

  static boolean gradient(double[] xyz, double[] actual) {
    double h = 1e-6;
    for (int i = 0; i < 9; i++) {
      double saved = xyz[i];
      xyz[i] = saved + h;
      double plus = energy(xyz);
      xyz[i] = saved - h;
      double minus = energy(xyz);
      xyz[i] = saved;
      if (!(Math.abs(actual[i] - (plus - minus) / (2 * h)) < 1e-6)) return false;
    }
    return true;
  }

  static void field(String table, int oxygen, int direction, int prep, int fixed) throws Exception {
    fields++;
    var m = water(oxygen, direction, prep);
    double[] input = coords(m);
    var ff = new ForceFieldMMFF94(m, table);
    var sorted = coords(m);
    check("start", Math.abs(ff.getTotalEnergy() - energy(sorted)) < 1e-11);
    check("map", Arrays.equals(ff.getCurrentPositions(), input));
    var ids = new int[Integer.bitCount(fixed)];
    int n = 0;
    for (int i = 0; i < 3; i++) if ((fixed & (1 << i)) != 0) ids[n++] = i;
    ff.setFixedAtoms(ids);
    var report = new StringBuilder();
    check("sum", ff.getTotalEnergy(report, false) == ff.getTotalEnergy());
    check(fixed == 7 ? "stationary" : "movable", ff.minimise() == 0);
    double[] p = ff.getCurrentPositions();
    for (int i : ids) for (int j = 3 * i; j < 3 * i + 3; j++) check("fixed", p[j] == input[j]);
    check("finalEnergy", Math.abs(ff.getTotalEnergy() - energy(coords(m))) < 1e-10);
    if (fixed != 7) check("decrease", ff.getTotalEnergy() < energy(sorted));
    ff.addEnergyTerm(
        new MMFFExternalPositionConstraint(new MMFFMolecule(m), 0, new double[] {0, 0, 0}, 1, 5));
    report.setLength(0);
    ff.getTotalEnergy(report, false);
    String[] rows = report.toString().split("\\n");
    check("report", rows[rows.length - 1].split("\\t")[4].equals("0"));
  }

  static void pose(boolean ido, int oxygen, int direction, int prep) {
    poses++;
    var m = water(oxygen, direction, prep);
    var conf = new Conformer(m);
    // Build grid from a separate, prepared molecule to avoid touching the test input.
    var grid = new MoleculeGrid(water(0, 1, Molecule.cHelperCIP), .5, new Coordinates(12, 12, 12));
    var receptor = new Molecule3D();
    AbstractScoringEngine engine =
        ido
            ? new IdoScore(receptor, Set.of(), new int[0], grid)
            : new ChemPLP(receptor, Set.of(), grid);
    var source = conf;
    var pose = new LigandPose(conf, engine, 0);
    String key = prep == 0 ? "raw" : "prepared";
    conf = pose.getLigConf();
    double[] expected = coords(conf.getMolecule());
    check(key + "Order", Arrays.equals(expected, pose.getCartState()));
    check(key + "Inactive", engine.getFGValue(new double[9]) == 0);
    // Deliberately stretch one O-H bond beyond both strain cutoffs.
    int atom = 0;
    while (conf.getX(atom) != 1) atom++;
    for (int i = 0; i < 3; i++) if (expected[3 * i] == 1) expected[3 * i] = 1.35;
    conf.getCoordinates(atom).scale(1.35);
    double e = energy(expected);
    if (!(e > 20)) throw new AssertionError("inactive strain");
    double[] g = new double[9];
    check(key + "Energy", Math.abs(engine.getFGValue(g) - e) < 1e-10);
    check(key + "Gradient", gradient(expected, g));
    if (!ido) {
      check(key + "Strain", Math.abs(engine.getContributions().get("STRAIN") - (e - 10)) < 1e-10);
      // Compare scalar work for a translation of the entire live pose.
      // The initial MMFF geometry is restored by setState.
      var state = pose.getState();
      pose.setState(state);
      var live = new PositionConstraint(pose.getLigConf(), 0, 50, .25);
      var original = new PositionConstraint(source, 0, 50, .25);
      pose.addPositionalConstraints(.25);
      state[0] = .5;
      pose.setState(state);
      double restrained = engine.getFGValue(new double[9]);
      pose.removeConstraints();
      double free = engine.getFGValue(new double[9]);
      double work = .5 * 50 * .25 * .25;
      check("restraint", Math.abs(restrained - free - work) < 1e-10);
      check("live", Math.abs(live.getFGValue(new double[9]) - work) < 1e-10);
      check(
          "source",
          Math.abs(original.getFGValue(new double[9]) - (source == conf ? work : 0)) < 1e-10);
    }
  }

  public static void main(String[] args) throws Exception {
    for (String table : List.of(MMFF94, MMFF94S, MMFF94SPLUS)) {
      initialize(table);
      for (int prep :
          new int[] {0, Molecule.cHelperNeighbours, Molecule.cHelperRings, Molecule.cHelperCIP}) {
        var carbon = new StereoMolecule();
        carbon.addAtom(6);
        if (prep != 0) carbon.ensureHelperArrays(prep);
        try {
          new ForceFieldMMFF94(carbon, table);
          check("implicit", false);
        } catch (IllegalArgumentException expected) {
        }
        for (int o = 0; o < 3; o++)
          for (int dir = 1; dir <= 2; dir++) {
            for (int fixed = 0; fixed < 8; fixed++) field(table, o, dir, prep, fixed);
            if (table.equals(MMFF94SPLUS))
              for (boolean ido : new boolean[] {false, true}) pose(ido, o, dir, prep);
          }
      }
    }
    System.out.println(fields + " fields " + poses + " poses " + errors);
    if (args.length == 0 && !errors.isEmpty()) throw new AssertionError(errors);
  }
}
