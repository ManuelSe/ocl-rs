import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.docking.LigandPose;
import com.actelion.research.chem.docking.scoring.ChemPLP;
import com.actelion.research.chem.io.pdb.calc.MoleculeGrid;
import java.util.*;
import org.junit.jupiter.api.Test;

class MetalCoordinationTest {
  // docking-012
  private static final boolean PIN = true;

  private static Coordinates v(double x, double y, double z) {
    return new Coordinates(x, y, z);
  }

  private static Coordinates frame(Coordinates c, boolean move) {
    return move ? v(c.z + 4, c.x - 2, c.y + 3) : new Coordinates(c);
  }

  private static LigandPose pose(
      int element, List<Coordinates> occupied, boolean move, boolean fullSite) {
    var receptor = new Molecule3D();
    receptor.setAtomCharge(receptor.addAtom(element), 2);
    receptor.getAtomCoordinates(0).set(frame(v(0, 0, 0), move));
    var site = new HashSet<Integer>();
    site.add(0);
    for (Coordinates c : occupied) {
      int a = receptor.addAtom(8);
      receptor.getAtomCoordinates(a).set(frame(c, move));
      if (fullSite) site.add(a);
    }
    receptor.ensureHelperArrays(Molecule.cHelperCIP);
    var grid = new MoleculeGrid(receptor, .5, v(8, 8, 8));
    var engine = new ChemPLP(receptor, site, grid);
    // The probe oxygen accepts, has no heavy neighbours and also donates.
    var probe = new StereoMolecule();
    probe.addAtom(8);
    probe.addBond(0, probe.addAtom(1), 1);
    probe.addBond(0, probe.addAtom(1), 1);
    probe.getAtomCoordinates(1).set(move ? v(0, 1, 0) : v(1, 0, 0));
    probe.getAtomCoordinates(2).set(move ? v(0, 0, 1) : v(0, 1, 0));
    probe.ensureHelperArrays(Molecule.cHelperCIP);
    return new LigandPose(new Conformer(probe), engine, 1000);
  }

  private static double metal(LigandPose pose, Coordinates point, boolean move) {
    var target = frame(point, move);
    pose.setState(new double[] {target.x, target.y, target.z, 0, 0, 0});
    assertEquals(0, pose.getLigConf().getCoordinates(0).distance(target), 1e-12);
    return pose.getContributions().get("METAL");
  }

  private static List<Coordinates> four() {
    return List.of(v(0, 0, 2.2), v(2.1, 0, 0), v(-1.1, 1.905, 0), v(-1.1, -1.905, 0));
  }

  private static void screen(List<Coordinates> occupied, boolean move) {
    var p = pose(30, occupied, move, false);
    // The vacant axial site is tilted slightly toward negative x.
    var target = v(.52, 0, -2.2);
    double expected = PIN ? 0 : -6;
    assertEquals(expected, metal(p, target, move));
    double r = Math.hypot(.52, 2.2);
    double repulsive = 20 - 19.95 * r / 3.2;
    assertEquals(repulsive, p.getContributions().get("PLP"), 1e-12);
    assertEquals(expected + repulsive, p.getFGValue(new double[6]), 1e-12);
    // There is only one vacancy in the five-coordinate template.
    assertEquals(PIN ? -6 : 0, metal(p, v(-2.2, 0, .4), move));
    for (var occupiedSite : occupied) assertEquals(0, metal(p, occupiedSite, move));
    assertEquals(expected, metal(p, target, move));
  }

  private static void permutations(List<Coordinates> order, int index) {
    if (index == 4) {
      for (boolean move : List.of(false, true)) screen(order, move);
      return;
    }
    for (int j = index; j < 4; j++) {
      Collections.swap(order, index, j);
      permutations(order, index + 1);
      Collections.swap(order, index, j);
    }
  }

  @Test
  void tiltedRamp() {
    // Mirror symmetry reduces the least-squares rotation to one angle about y.
    var occupied = new ArrayList<>(four());
    occupied.set(1, v(2.3, 0, 0));
    double angle = Math.atan2(-.044, 11.352);
    double x = .02 - 2.64 * Math.sin(angle);
    double z = .44 - 2.64 * Math.cos(angle);
    double scale = 2.2 / Math.hypot(x, z);
    for (boolean move : List.of(false, true)) {
      for (int first = 0; first < 4; first++) {
        var p = pose(30, occupied, move, false);
        for (double lateral : new double[] {-.6, -.65, -.7, -.75}) {
          double d = Math.hypot(lateral - scale * x, -2.2 - scale * z);
          assertTrue(.6 < d && d < .8);
          assertEquals(PIN ? 0 : 30 * (d - .8), metal(p, v(lateral, 0, -2.2), move), 1e-10);
        }
        Collections.rotate(occupied, -1);
      }
    }
  }

  @Test
  void axialFirst() {
    permutations(new ArrayList<>(four()), 1);
    for (boolean move : List.of(false, true)) {
      var p = pose(30, four(), move, true);
      assertEquals(PIN ? 0 : -6, metal(p, v(.52, 0, -2.2), move));
    }
  }

  @Test
  void equatorialFirst() {
    var oxygens = new ArrayList<>(four());
    for (int i = 0; i < 3; i++) {
      Collections.rotate(oxygens, -1);
      permutations(oxygens, 1);
    }
  }

  @Test
  void equatorialPlane() {
    // The three 120-degree neighbours allow both axial sites.
    var p =
        pose(
            30,
            List.of(v(2.2, 0, 0), v(-1.1, 1.1 * Math.sqrt(3), 0), v(-1.1, -1.1 * Math.sqrt(3), 0)),
            false,
            false);
    assertEquals(PIN ? -6 : -12, metal(p, v(0, 0, 2.2), false) + metal(p, v(0, 0, -2.2), false));
  }

  @Test
  void symmetricControls() {
    // Any pair of normalized vectors in this tetrahedron has dot product -1/3.
    var tetra =
        List.of(
            v(2.2 * Math.sqrt(8) / 3, 0, -2.2 / 3),
            v(-2.2 * Math.sqrt(2) / 3, 2.2 * Math.sqrt(6) / 3, -2.2 / 3),
            v(-2.2 * Math.sqrt(2) / 3, -2.2 * Math.sqrt(6) / 3, -2.2 / 3));
    // Exact stored tetrahedral coordinates, slightly different from the mathematical ideal.
    var stored = List.of(v(2.074, 0, -.733), v(-1.037, 1.796, -.733), v(-1.037, -1.796, -.733));
    var octa = List.of(v(2.2, 0, 0), v(-2.2, 0, 0), v(0, 2.2, 0), v(0, -2.2, 0), v(0, 0, -2.2));
    for (var shape : List.of(tetra, stored, octa)) {
      for (boolean move : List.of(false, true)) {
        var p = pose(30, shape, move, false);
        for (var occupied : shape) assertEquals(0, metal(p, occupied, move));
        assertEquals(-6, metal(p, v(0, 0, 2.2), move));
        // Invert the ramp at two axial probes. Both must imply the same site height.
        double outer = metal(p, v(0, 0, 2.9), move), inner = metal(p, v(0, 0, 1.5), move);
        if (shape == octa) assertEquals(-3, outer, 1e-10);
        double sx =
            (squared(metal(p, v(-.7, 0, 2.2), move)) - squared(metal(p, v(.7, 0, 2.2), move)))
                / 2.8;
        double sy =
            (squared(metal(p, v(0, -.7, 2.2), move)) - squared(metal(p, v(0, .7, 2.2), move)))
                / 2.8;
        double sz = Math.sqrt(2.2 * 2.2 - sx * sx - sy * sy);
        double d = Math.sqrt(sx * sx + sy * sy + (2.9 - sz) * (2.9 - sz));
        assertEquals(30 * (d - .8), outer, 1e-10);
        assertEquals(height(2.9, outer), height(1.5, inner), 1e-12);
        assertEquals(0, metal(p, v(0, 0, 3.1), move));
        assertEquals(0, metal(p, v(0, 0, -2.2), move));
      }
    }
    var six = new ArrayList<>(octa);
    six.add(v(0, 0, 2.2));
    var full = pose(30, six, false, false);
    for (var c : six) assertEquals(0, metal(full, c, false));
  }

  private static double squared(double energy) {
    assertTrue(energy < 0 && energy > -6);
    double distance = .8 + energy / 30;
    return distance * distance;
  }

  private static double height(double z, double energy) {
    return (z * z + 2.2 * 2.2 - squared(energy)) / (2 * z);
  }

  @Test
  void simpleMetals() {
    // Mg and Ca depend on radial distance alone, without a site assignment.
    for (int element : List.of(12, 20)) {
      var p = pose(element, four(), false, false);
      for (var c : four()) assertEquals(-6, metal(p, c, false));
      for (double r : new double[] {2.2, 2.7, 2.8, 2.9, 3.1}) {
        double e = -6 * Math.max(0, Math.min(1, (3 - r) / .4));
        assertEquals(e, metal(p, v(0, 0, r), false), 1e-12);
        assertEquals(e, metal(p, v(-r, 0, 0), false), 1e-12);
      }
    }
  }
}
