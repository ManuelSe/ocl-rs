import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.docking.LigandPose;
import com.actelion.research.chem.docking.scoring.*;
import com.actelion.research.chem.forcefield.mmff.*;
import com.actelion.research.chem.io.pdb.calc.MoleculeGrid;
import java.lang.reflect.Method;
import java.util.*;

/** Fixed-coordinate energy and derivative comparisons. No receptor atoms or pose search. */
public class MmffOrderPaths {
  private static final boolean[] BOTH = {false, true};
  private static Method raw;
  private static int waters, geometry, numbers, joint, projected, restraints, gradients;
  private static int chlorine, slopes, reports, current;
  private static double maxError;

  private static void require(boolean ok, String what) {
    if (!ok) throw new AssertionError(what);
  }

  private static boolean near(double x, double y) {
    return Math.abs(x - y) < 1e-10;
  }

  // Water types 31 and 70. The only active contributions are two stretches,
  // one nonlinear bend and the stretch-bend coupling.
  private static double stretch(double x) {
    return 143.9325 * 7.880 * x * x * (.5 - x + 7 * x * x / 6);
  }

  private static double waterEnergy(double[] p) {
    double a = 0, b = 0, dot = 0;
    for (int i = 0; i < 3; i++) {
      double u = p[i + 3] - p[i], v = p[i + 6] - p[i];
      a += u * u;
      b += v * v;
      dot += u * v;
    }
    double r = Math.sqrt(a), s = Math.sqrt(b);
    double d = Math.toDegrees(Math.acos(dot / (r * s))) - 103.978;
    double t = Math.toRadians(d);
    return stretch(r - .969)
        + stretch(s - .969)
        + 143.9325 * (.658 * t * t * (1 - .006981317 * d) / 2 + .210 * t * (r + s - 1.938));
  }

  private static void derivative(ForceFieldMMFF94 field, double[] p) throws Exception {
    // This API existed before the unscaled derivative was introduced.
    double[] scaled = new double[9], sum = new double[9];
    Arrays.fill(sum, 3.25);
    field.addGradient(scaled);
    if (raw != null) raw.invoke(field, sum);
    for (double h : new double[] {1e-5, 1e-6}) {
      double[] oracle = new double[9];
      for (int i = 0; i < 9; i++) {
        double[] hi = p.clone(), lo = p.clone();
        hi[i] += h;
        lo[i] -= h;
        oracle[i] = (waterEnergy(hi) - waterEnergy(lo)) / (2 * h);
      }
      // For this panel positive derivatives are either below 100 or between 100 and 1000.
      double max = Arrays.stream(oracle).max().orElseThrow();
      require(max < 1000, "unexpected derivative range");
      double scale = max > 100 ? .01 : .1;
      for (int i = 0; i < 9; i++) {
        double error = Math.abs(scaled[i] / scale - oracle[i]);
        if (raw != null) error = Math.max(error, Math.abs(sum[i] - 3.25 - oracle[i]));
        require(error < 1e-6, "water slope " + i + " error " + error);
        maxError = Math.max(maxError, error);
      }
    }
    gradients++;
  }

  private static boolean consecutive(StringBuilder rows, int count) {
    String[] lines = rows.toString().split("\n");
    require(lines.length == count + 1 && lines[0].startsWith("no\ttype\t"), "report layout");
    for (int i = 1; i < lines.length; i++) if (!lines[i].startsWith(i + "\t")) return false;
    return true;
  }

  private static void water(
      String table,
      String order,
      int helper,
      boolean reverse,
      double r,
      double s,
      boolean readFirst)
      throws Exception {
    var m = new StereoMolecule();
    int o = order.indexOf('O'), x = order.indexOf('X'), y = order.indexOf('Y');
    for (int i = 0; i < 3; i++) m.addAtom(i == o ? 8 : 1);
    m.setAtomX(x, r);
    m.setAtomY(y, s);
    m.addBond(o, reverse ? y : x, cBondTypeSingle);
    m.addBond(o, reverse ? x : y, cBondTypeSingle);
    // Only one heavy atom. Neighbour preparation swaps it with slot zero.
    double[] input = new double[9], sorted = new double[9];
    input[3 * x] = r;
    input[3 * y + 1] = s;
    sorted[3 * (x == 0 ? o : x)] = r;
    sorted[3 * (y == 0 ? o : y) + 1] = s;
    if (helper != 0) m.ensureHelperArrays(helper);
    var field = new ForceFieldMMFF94(m, table);
    var rows = new StringBuilder();
    double energy = readFirst ? field.getTotalEnergy() : field.getTotalEnergy(rows, false);
    require(
        energy == (readFirst ? field.getTotalEnergy(rows, false) : field.getTotalEnergy()),
        "detail changes total");
    double[] state = new double[9];
    field.getState(state);
    boolean match =
        Arrays.equals(sorted, state)
            && Arrays.equals(helper == 0 ? input : sorted, field.getCurrentPositions())
            && near(energy, waterEnergy(sorted));
    boolean numbered = consecutive(rows, 4);
    if (match) geometry++;
    if (numbered) numbers++;
    if (match && numbered) joint++;
    waters++;

    // Remove construction order as a variable for the remaining controls.
    field.setState(sorted);
    require(near(field.getTotalEnergy(), waterEnergy(sorted)), "explicit state");
    derivative(field, sorted);
    field.setFixedAtoms(new int[] {0, 1, 2});
    if (field.run_minimiser(1, 1e-12, 1e-8) == 0) projected++;
    field.getState(state);
    require(Arrays.equals(sorted, state), "fixed atoms moved");
    var mol = field.getMMFFMolecule();
    field.addEnergyTerm(new MMFFExternalPositionConstraint(mol, 0, new double[] {0, 0, 0}, 4, 0));
    field.addEnergyTerm(new MMFFExternalPositionConstraint(mol, 1, new double[] {0, 0, 0}, 4, 0));
    field.addEnergyTerm(new MMFFExternalPositionConstraint(mol, 0, new double[] {1, 0, 0}, 4, 0));
    rows.setLength(0);
    require(field.getTotalEnergy(rows, true) == 2, "filtered restraint energy");
    if (consecutive(rows, 2)
        && rows.toString().lines().skip(1).allMatch(line -> line.split("\t")[4].equals("0")))
      restraints++;
  }

  private static void chlorine(boolean plp, double x, boolean reportFirst) {
    var m = new SmilesParser().parseMolecule("ClCl");
    m.getAtomCoordinates(0).set(0, 0, 0);
    m.getAtomCoordinates(1).set(2.02, 0, 0);
    m.ensureHelperArrays(cHelperCIP);
    var grid = new MoleculeGrid(m, .5, new Coordinates(12, 12, 12));
    AbstractScoringEngine engine =
        plp
            ? new ChemPLP(new Molecule3D(), Set.of(), grid)
            : new IdoScore(new Molecule3D(), Set.of(), new int[0], grid);
    var pose = new LigandPose(new Conformer(m), engine, 0);
    pose.getLigConf().setX(1, 2.02 + x);
    double k = .5 * 143.9325 * 3.1994717960125834;
    double e = k * x * x * (1 - 2 * x + 7 * x * x / 3);
    boolean active = e > (plp ? 10 : 20);
    double derivative = active ? k * x * (2 - 6 * x + 28 * x * x / 3) : 0;
    double[] g = {2, 3, 5, 7, 11, 13};
    double pre = plp && reportFirst ? pose.getContributions().get("STRAIN") : 0;
    require(near(engine.getFGValue(g), active ? e : 0), "Cl-Cl energy");
    if (near(g[0], 2 - derivative) && near(g[3], 7 + derivative)) slopes++;
    require(g[1] == 3 && g[2] == 5 && g[4] == 11 && g[5] == 13, "transverse components");
    chlorine++;
    if (plp) {
      if (!reportFirst) pre = pose.getContributions().get("STRAIN");
      if (near(pre, Math.max(0, e - 10))) current++;
      reports++;
      require(near(m.getAtomX(1), 2.02), "report modified source");
      pose.getScore();
      require(
          near(pose.getContributions().get("STRAIN"), Math.max(0, e - 10)), "score-first control");
    }
  }

  public static void main(String[] args) throws Exception {
    try {
      raw = ForceFieldMMFF94.class.getMethod("addEnergyGradient", double[].class);
    } catch (NoSuchMethodException oldAPI) {
      raw = null;
    }
    for (String table : List.of(MMFF94, MMFF94S, MMFF94SPLUS)) {
      initialize(table);
      for (String order : List.of("OXY", "OYX", "XOY", "YOX", "XYO", "YXO"))
        for (int helper : new int[] {0, cHelperNeighbours, cHelperRings, cHelperCIP})
          for (boolean reverse : BOTH)
            for (double r : new double[] {.969, 1, 1.22})
              for (double s : new double[] {.969, 1})
                for (boolean first : BOTH) water(table, order, helper, reverse, r, s, first);
    }
    for (double x : new double[] {0, .1, .32, .4, .5, -.3}) {
      for (boolean reportFirst : BOTH) chlorine(true, x, reportFirst);
      chlorine(false, x, false);
    }
    System.out.printf(
        Locale.ROOT,
        "water %d geometry %d numbered %d joint %d projected %d restraints %d gradients %d raw %s"
            + " error %.3g%n",
        waters,
        geometry,
        numbers,
        joint,
        projected,
        restraints,
        gradients,
        raw != null,
        maxError);
    System.out.printf("chlorine slopes %d/%d reports %d/%d%n", slopes, chlorine, current, reports);
    if (!Arrays.equals(args, new String[] {"observe"})) {
      require(joint == waters && projected == waters && restraints == waters, "MMFF differences");
      if (!Arrays.equals(args, new String[] {"mmff"}))
        require(raw != null && slopes == chlorine && current == reports, "strain differences");
    }
  }
}
