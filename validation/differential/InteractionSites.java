import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.interactions.statistics.InteractionAtomTypeCalculator.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.docking.*;
import com.actelion.research.chem.docking.scoring.IdoScore;
import com.actelion.research.chem.interactions.statistics.InteractionDistanceStatistics;
import com.actelion.research.chem.io.pdb.calc.MoleculeGrid;
import java.util.*;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

/** Mapped oxygen types and a single-site IdoScore. Run with assertions enabled. */
class InteractionSites {
  record Case(String name, String smiles, String groups) {}

  // Expected high group field for each oxygen in input order.
  static final Case[] CASES = {
    new Case("acid", "CC(=O)O", "33"),
    new Case("acetate", "CC(=O)[O-]", "33"),
    new Case("formate", "[O-]C=O", "33"),
    new Case("acidD", "CC(=O)O[2H]", "33"),
    new Case("acidT", "[3H]OC(=O)C", "33"),
    new Case("acid18", "CC(=[18O])O", "33"),
    new Case("ester", "COC(=O)C", "22"),
    new Case("esterD", "[2H]COC(=O)C", "22"),
    new Case("protonated", "COC(=[OH+])C", "22"),
    new Case("protonatedD", "CC(=[O+][2H])OC", "22"),
    new Case("anhydride", "CC(=O)OC(=O)C", "222"),
    new Case("lactone", "O=C1OCCC1", "22"),
    new Case("ketone", "CC(=O)C", "0"),
    new Case("amide", "CC(=O)N", "9"),
    new Case("sulfonic", "CS(=O)(=O)O", "555"),
    new Case("sulfonate", "CS(=O)(=O)[O-]", "555"),
    new Case("sulfone", "CS(=O)(=O)C", "88"),
    new Case("sulfonicEster", "CS(=O)(=O)OC", "880"),
    new Case("phosphonic", "CP(=O)(O)O", "666"),
    new Case("phosphonate", "CP(=O)([O-])[O-]", "666"),
    new Case("phosphonicEster", "CP(=O)(OC)OC", "000"),
    new Case("acidDS", "O=C(O[2H])CS(=O)(=O)O", "33555"),
    new Case("acidDP", "O=C(O[2H])CP(=O)(O)O", "33666"),
    new Case("esterS", "COC(=[OH+])CS(=O)(=O)O", "22555"),
    new Case("esterP", "COC(=[OH+])CP(=O)(O)O", "22666"),
    new Case("acylPhosphate", "CC(=O)OP(=O)(O)O", "22666"),
    new Case("acylSulfonate", "CC(=O)OS(=O)(=O)C", "2288"),
    new Case("esterCarboxylate", "COC(=O)C(=O)[O-]", "2233")
  };

  static void require(boolean value) {
    if (!value) throw new AssertionError();
  }

  static int site(StereoMolecule m, int id) {
    for (int a = 0; a < m.getAllAtoms(); a++) if (m.getAtomMapNo(a) == id) return a;
    throw new AssertionError(id);
  }

  static StereoMolecule prepare(String smiles, boolean explicit, int seed) {
    var parser = new SmilesParser();
    parser.setRandomSeed(551);
    var m = parser.parseMolecule(smiles);
    for (int a = 0; a < m.getAllAtoms(); a++) {
      m.setAtomMapNo(a, a + 1, false);
      m.getAtomCoordinates(a).set(a, a % 3, 0.25 * a);
    }
    if (explicit) ConformerGenerator.addHydrogenAtoms(m);
    if (seed != 0) {
      var random = new Random(seed);
      for (int a = 1; a < m.getAllAtoms(); a++) m.swapAtoms(a, random.nextInt(a + 1));
      for (int b = 1; b < m.getAllBonds(); b++) m.swapBonds(b, random.nextInt(b + 1));
    }
    m.invalidateHelperArrays(cHelperAll);
    return m;
  }

  static Set<String> graph(StereoMolecule m) {
    Set<String> result = new TreeSet<>();
    for (int a = 0; a < m.getAllAtoms(); a++) {
      if (m.getAtomMapNo(a) != 0)
        result.add(
            m.getAtomMapNo(a)
                + ":"
                + m.getAtomicNo(a)
                + ":"
                + m.getAtomCharge(a)
                + ":"
                + m.getAtomMass(a));
    }
    for (int b = 0; b < m.getAllBonds(); b++) {
      int x = m.getAtomMapNo(m.getBondAtom(0, b)), y = m.getAtomMapNo(m.getBondAtom(1, b));
      if (x * y != 0) result.add(Math.min(x, y) + "-" + Math.max(x, y) + ":" + m.getBondOrder(b));
    }
    return result;
  }

  static double contact(StereoMolecule m, int a, int[] types) {
    var carbon = prepare("C", true, 0);
    carbon.ensureHelperArrays(cHelperCIP);
    carbon.getAtomCoordinates(0).set(0, 0, 0);
    int i = 1;
    for (int x : new int[] {-1, 1})
      for (int y : new int[] {-1, 1})
        carbon.getAtomCoordinates(i++).set(.625 * x, .625 * y, .625 * x * y);
    var receptor = new StereoMolecule(m);
    receptor.ensureHelperArrays(cHelperCIP);
    receptor.getAtomCoordinates(a).set(3.9, 0, 0);
    var grid = new MoleculeGrid(carbon, .5, new Coordinates(12, 12, 12));
    var engine = new IdoScore(receptor, Set.of(a), types, grid);
    var pose = new LigandPose(new Conformer(carbon), engine, 0);
    require(engine.getBumpTerm() == 0);
    return pose.getScore();
  }

  static void sample(Case c, int seed, int level, boolean explicit) {
    var baseline = prepare(c.smiles, false, 0);
    var m = prepare(c.smiles, explicit, seed);
    var expected = graph(baseline);
    require(expected.equals(graph(m)));
    var ids = new ArrayList<Integer>();
    for (int a = 0; a < baseline.getAllAtoms(); a++)
      if (baseline.getAtomicNo(a) == 8) ids.add(baseline.getAtomMapNo(a));
    require(ids.size() == c.groups.length());
    m.ensureHelperArrays(level);
    var types = DockingEngine.getReceptorAtomTypes(m);
    var bulk = new Molecule3D(m);
    bulk.ensureHelperArrays(level);
    setInteractionTypes(bulk);
    StringBuilder observed = new StringBuilder();
    int freshMiss = 0, unavailable = 0;
    for (int i = 0; i < ids.size(); i++) {
      int id = ids.get(i), a = site(m, id);
      int type = getAtomType(m, a), group = type >>> 16;
      require(type == types[a] && type == bulk.getInteractionAtomType(site(bulk, id)));
      observed.append(group);
      var fresh = prepare(c.smiles, explicit, seed);
      int original = site(fresh, id);
      try {
        if (getAtomType(fresh, original) != type) freshMiss++;
      } catch (NullPointerException ex) {
        unavailable++;
      }
      require(graph(fresh).equals(expected));
      if (seed == 0 && level == cHelperCIP) {
        int desired = ((c.groups.charAt(i) - '0') << 16) | (type & 65535);
        double actual = contact(m, a, types);
        var curve = InteractionDistanceStatistics.getInstance().getFunction(390, desired);
        double target = curve == null ? 0 : curve.getSpline().value(3.9);
        var selected = InteractionDistanceStatistics.getInstance().getFunction(390, type);
        require(
            Math.abs(actual - (selected == null ? 0 : selected.getSpline().value(3.9))) <= 1e-11);
        System.out.printf(
            Locale.ROOT,
            "contact %s %s %d %d %d %.12f %.12f%n",
            c.name,
            explicit,
            id,
            group,
            desired >>> 16,
            actual,
            target);
      }
    }
    require(graph(m).equals(expected) && graph(bulk).equals(expected));
    baseline.ensureHelperArrays(cHelperCIP);
    String rmsd = "ok";
    try {
      var original = new Conformer(baseline);
      var changed = new Conformer(m);
      double value = new SymmetryCorrectedRMSDCalculator(original, changed).calculate();
      for (int a = 0; a < m.getAllAtoms(); a++) changed.getCoordinates(a).add(0.3, -0.4, 1.2);
      double shifted = new SymmetryCorrectedRMSDCalculator(original, changed).calculate();
      if (!(Math.abs(value) < 1e-10 && Math.abs(shifted - 1.3) < 1e-10)) rmsd = "shift";
    } catch (AssertionError ex) {
      if (!ex.getStackTrace()[0].getMethodName().equals("getAssignments")) throw ex;
      rmsd = "types";
    }
    System.out.println(
        "types "
            + c.name
            + " "
            + explicit
            + " "
            + seed
            + " "
            + level
            + " "
            + c.groups
            + " "
            + observed
            + " "
            + freshMiss
            + " "
            + unavailable
            + " "
            + rmsd);
  }

  // Mixed carbonate and isotopic P/S schemes have no presumed target.
  static void limits() {
    for (String text : List.of("COC(=O)O", "CS(=O)(=O)O[2H]", "CP(=O)(O[2H])O")) {
      for (boolean explicit : new boolean[] {false, true}) {
        Set<String> assignments = new TreeSet<>();
        for (int seed = 0; seed < 10; seed++) {
          var m = prepare(text, explicit, seed);
          m.ensureHelperArrays(cHelperCIP);
          var result = new StringBuilder();
          for (int id = 1; id <= m.getAtoms(); id++) {
            int a = site(m, id);
            if (m.getAtomicNo(a) == 8) result.append(getAtomType(m, a) >>> 16);
          }
          assignments.add(result.toString());
        }
        System.out.println("limit " + text + " " + explicit + " " + String.join("/", assignments));
      }
    }
  }

  public static void main(String[] args) {
    require(SymmetryCorrectedRMSDCalculator.class.desiredAssertionStatus());
    limits();
    for (var c : CASES)
      for (boolean explicit : new boolean[] {false, true})
        for (int seed = 0; seed < 6; seed++)
          for (int level : new int[] {cHelperCIP, cHelperRings}) sample(c, seed, level, explicit);
  }
}
