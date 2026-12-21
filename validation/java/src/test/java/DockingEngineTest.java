import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.docking.DockingEngine;
import com.actelion.research.chem.docking.DockingEngine.DockingResult;
import com.actelion.research.chem.docking.DockingEngine.ScoringFunction;
import com.actelion.research.chem.docking.DockingFailedException;
import com.actelion.research.chem.docking.LigandPose;
import com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94;
import com.actelion.research.chem.Coordinates;
import com.actelion.research.chem.Molecule3D;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.docking.scoring.ChemPLP;
import com.actelion.research.chem.io.pdb.calc.MoleculeGrid;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.concurrent.atomic.AtomicInteger;
import org.junit.jupiter.api.Test;

class DockingEngineTest {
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

  private static DockingEngine engine(StereoMolecule r, StereoMolecule ref) throws DockingFailedException {
    var engine = new DockingEngine(r, ref, 3, 1, 12, ScoringFunction.CHEMPLP);
    engine.setMCSReference(ref);
    return engine;
  }

  private static double[] xyz(StereoMolecule m) {
    double[] result = new double[3 * m.getAllAtoms()];
    for (int i = 0; i < m.getAllAtoms(); i++) {
      result[3*i] = m.getAtomX(i);
      result[3*i+1] = m.getAtomY(i);
      result[3*i+2] = m.getAtomZ(i);
    }
    return result;
  }

  private static double pair(double d) {
    if (d < 3.4) return 20 * (1 - d / 3.4);
    if (d < 3.6) return -2 * (d - 3.4);
    if (d < 4.5) return -.4;
    if (d < 5.5) return -.4 * (5.5 - d);
    return 0;
  }

  private static void checkScore(StereoMolecule r, DockingResult result, double minimum) {
    var m = new StereoMolecule(result.getPose());
    m.ensureHelperArrays(Molecule.cHelperCIP);
    assertEquals(4, m.getAtoms());
    assertEquals(14, m.getAllAtoms());
    assertEquals(result.getInput().getIDCode(), m.getIDCode());
    double plp = 0;
    for (int i = 0; i < m.getAtoms(); i++)
      for (int j = 0; j < r.getAtoms(); j++)
        plp += pair(m.getAtomCoordinates(i).distance(r.getAtomCoordinates(j)));
    assertTrue(plp < 0);
    var terms = result.getContributions();
    assertEquals(plp, terms.get("PLP"), 1e-9);
    assertEquals(0, terms.get("HBOND"), 0);
    assertEquals(0, terms.get("METAL"), 0);
    var mmff = new ForceFieldMMFF94(m, ForceFieldMMFF94.MMFF94SPLUS,
        Map.of("dielectric constant", 80.0));
    double strain = mmff.getTotalEnergy() - minimum;
    assertEquals(Math.max(0, strain - 10), terms.get("STRAIN"), 1e-9);
    assertEquals(plp - Math.min(10, strain), result.getScore(), 1e-9);
  }

  private static void replay(DockingResult expected, DockingResult actual) {
    assertEquals(expected.getScore(), actual.getScore(), 1e-9);
    assertArrayEquals(xyz(expected.getPose()), xyz(actual.getPose()), 1e-9);
  }

  @Test void rankedSearchAndReplay() throws Exception {
    assertEquals(12345L, LigandPose.SEED);
    var r = shell();
    var ref = reference();
    var query = new SmilesParser().parseMolecule("CCCC");
    var beforeR = xyz(r);
    var beforeRef = xyz(ref);
    var beforeQuery = xyz(query);
    double minimum = DockingEngine.calculateMinConformerEnergy(query);
    var e = engine(r, ref);
    var results = e.dockMolecule(query, 3);
    assertEquals(3, results.length);
    assertEquals(minimum, e.getMinConformerEnergy(), 1e-9);
    for (int i = 0; i < results.length; i++) {
      assertSame(query, results[i].getInput());
      checkScore(r, results[i], minimum);
      if (i > 0) assertTrue(results[i-1].getScore() < results[i].getScore());
    }
    var capped = engine(r, ref).dockMolecule(query, 2);
    assertEquals(2, capped.length);
    replay(results[0], capped[0]);
    replay(results[1], capped[1]);
    replay(results[0], engine(r, ref).dockMolecule(query));
    assertArrayEquals(beforeR, xyz(r));
    assertArrayEquals(beforeRef, xyz(ref));
    assertArrayEquals(beforeQuery, xyz(query));
    var second = xyz(results[1].getPose());
    results[0].getPose().translate(7, 0, 0);
    assertArrayEquals(second, xyz(results[1].getPose()));
    assertArrayEquals(beforeQuery, xyz(query));
  }

  @Test void cancellationKeepsFirstCompletedPose() throws Exception {
    var r = shell();
    var e = engine(r, reference());
    var polls = new AtomicInteger();
    e.setThreadMaster(() -> polls.incrementAndGet() > 0);
    var results = e.dockMolecule(new SmilesParser().parseMolecule("CCCC"), 3);
    assertEquals(1, polls.get());
    assertEquals(1, results.length);
    checkScore(r, results[0], e.getMinConformerEnergy());
  }

  @Test void freeAndLockedTorsion() throws Exception {
    var r = new Molecule3D(shell());
    var m = engine(r, reference()).dockMolecule(new SmilesParser().parseMolecule("CCCC")).getPose();
    var grid = new MoleculeGrid(m, .5, new Coordinates(12, 12, 12));
    var site = new HashSet<Integer>();
    DockingEngine.getBindingSiteAtoms(r, site, grid, true);
    var pose = new LigandPose(new Conformer(m), new ChemPLP(r, site, grid), 0);
    var initial = pose.getState();
    assertEquals(7, initial.length);
    int central = -1;
    for (int b = 0; b < m.getBonds(); b++)
      if (m.getConnAtoms(m.getBondAtom(0, b)) == 2 && m.getConnAtoms(m.getBondAtom(1, b)) == 2)
        central = b;
    assertTrue(central >= 0);
    pose.setMCSBondConstraints(List.of(central));
    pose.randomPerturbation();
    assertArrayEquals(initial, pose.getState());
    pose.setMCSBondConstraints(List.of());
    var random = new Random(12345L);
    for (int i = 0; i < 6; i++) {
      var before = pose.getState();
      double step = Math.PI * random.nextDouble();
      if (!random.nextBoolean()) step = -step;
      random.nextInt(1); // Select the only free torsion
      pose.randomPerturbation();
      var after = pose.getState();
      for (int j = 0; j < 6; j++) assertEquals(before[j], after[j]);
      assertEquals(0, Math.IEEEremainder(after[6] - before[6] - step, 2 * Math.PI), 1e-12);
    }
  }

  @Test void receptorNeedsExplicitHydrogens() {
    var r = new SmilesParser().parseMolecule("C");
    r.ensureHelperArrays(Molecule.cHelperCIP);
    assertThrows(DockingFailedException.class, () -> new DockingEngine(r, reference()));
  }

  @Test void defaultSearchOverloads() throws Exception {
    var receptor = shell();
    var ref = reference();
    var beforeR = xyz(receptor);
    var beforeRef = xyz(ref);
    assertEquals(6.0, DockingEngine.GRID_DIMENSION);
    DockingResult first = null;
    for (var engine : List.of(
        new DockingEngine(receptor, ref, 50, 10, 6.0, ScoringFunction.CHEMPLP),
        new DockingEngine(receptor, ref, 6.0),
        new DockingEngine(receptor, ref))) {
      engine.setMCSReference(ref);
      engine.setThreadMaster(() -> true);
      var query = new SmilesParser().parseMolecule("CCCC");
      var results = engine.dockMolecule(query, 3);
      assertEquals(1, results.length);
      assertSame(query, results[0].getInput());
      if (first == null) first = results[0];
      else replay(first, results[0]);
      assertArrayEquals(beforeR, xyz(receptor));
      assertArrayEquals(beforeRef, xyz(ref));
    }
  }
}
