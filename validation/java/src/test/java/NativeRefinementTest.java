import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.docking.*;
import com.actelion.research.chem.docking.DockingEngine.*;
import com.actelion.research.chem.docking.scoring.ChemPLP;
import com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94;
import com.actelion.research.chem.io.pdb.calc.MoleculeGrid;
import java.util.*;
import org.junit.jupiter.api.Test;

class NativeRefinementTest {
  private static final boolean PIN = true;

  // The heavy atoms form a deliberately planar ring. Explicit hydrogens occur in mirror pairs.
  private static StereoMolecule ring(int n) {
    var m = new StereoMolecule();
    double r = 1.53 / (2 * Math.sin(Math.PI / n));
    for (int i = 0; i < n; i++) {
      int c = m.addAtom(6);
      double t = 2 * Math.PI * i / n;
      m.getAtomCoordinates(c).set(r * Math.cos(t), r * Math.sin(t), 0);
      if (i > 0) m.addBond(i - 1, i, 1);
    }
    m.addBond(0, n - 1, 1);
    for (int i = 0; i < n; i++) {
      double t = 2 * Math.PI * i / n;
      for (int z : new int[] {-1, 1}) {
        int h = m.addAtom(1);
        m.getAtomCoordinates(h).set((r + .6) * Math.cos(t), (r + .6) * Math.sin(t), z * .91);
        m.addBond(i, h, 1);
      }
    }
    m.ensureHelperArrays(Molecule.cHelperCIP);
    m.translate(11, -8, 3);
    return m;
  }

  private static StereoMolecule remote() {
    var m = new StereoMolecule();
    m.addAtom(6);
    for (int i : new int[] {-1, 1})
      for (int j : new int[] {-1, 1}) {
        int h = m.addAtom(1);
        m.getAtomCoordinates(h).set(.625 * i, .625 * j, .625 * i * j);
        m.addBond(0, h, 1);
      }
    m.ensureHelperArrays(Molecule.cHelperCIP);
    m.translate(41, -8, 3);
    return m;
  }

  private static ForceFieldMMFF94 ff(StereoMolecule m) {
    String model = ForceFieldMMFF94.MMFF94SPLUS;
    if (ForceFieldMMFF94.table(model) == null) ForceFieldMMFF94.initialize(model);
    return new ForceFieldMMFF94(m, model, Map.of("dielectric constant", 80.0));
  }

  // Evaluate free conformers separately, checking final displacements stay below 0.5 Å.
  private static double[] references(StereoMolecule m) {
    var conformers = new ConformerSetGenerator(100).generateConformerSet(new StereoMolecule(m));
    double[] energies = new double[conformers.size()];
    int index = 0;
    for (var c : conformers) {
      var ligand = c.toMolecule();
      ligand.ensureHelperArrays(Molecule.cHelperParities);
      var f = ff(ligand);
      assertEquals(0, f.minimise());
      for (int i = 0; i < ligand.getAtoms(); i++)
        assertTrue(ligand.getAtomCoordinates(i).distance(c.getCoordinates(i)) < .5);
      energies[index++] = f.getTotalEnergy();
    }
    return energies;
  }

  private static double[] xyz(StereoMolecule m) {
    double[] v = new double[3 * m.getAllAtoms()];
    for (int i = 0; i < m.getAllAtoms(); i++) {
      v[3 * i] = m.getAtomX(i);
      v[3 * i + 1] = m.getAtomY(i);
      v[3 * i + 2] = m.getAtomZ(i);
    }
    return v;
  }

  private record Trial(double score, double internal, double[] xyz) {}

  private static Trial refine(StereoMolecule m, ScoringFunction function, int starts)
      throws Exception {
    var rec = remote();
    var before = xyz(m);
    var receptor = xyz(rec);
    var engine = new DockingEngine(rec, m, 1, starts, 8, function);
    double[] buffer = new double[before.length + 1];
    Arrays.fill(buffer, Double.NaN);
    double score = engine.refineNativePose(2, buffer);
    assertTrue(Double.isNaN(buffer[before.length]));
    double[] v = Arrays.copyOf(buffer, before.length);
    assertArrayEquals(before, xyz(m));
    assertArrayEquals(receptor, xyz(rec));
    for (int i = 0; i < m.getAllAtoms(); i++) {
      var p = new Coordinates(v[3 * i], v[3 * i + 1], v[3 * i + 2]);
      assertTrue(p.distance(m.getAtomCoordinates(i)) < .25);
      assertTrue(p.distance(rec.getAtomCoordinates(0)) > 25);
    }
    var f = ff(new StereoMolecule(m));
    f.setState(v);
    return new Trial(score, f.getTotalEnergy(), v);
  }

  @Test
  void lowStrain() throws Exception {
    var m = ring(5);
    var refs = references(m);
    assertEquals(1, refs.length);
    for (var function : ScoringFunction.values()) {
      assertSame(function, ScoringFunction.valueOf(function.name()));
      var r = refine(m, function, 1);
      double delta = r.internal - refs[0];
      assertTrue(delta > 0 && delta < 10);
      assertEquals(0, r.score, 1e-12);
    }
    assertThrows(IllegalArgumentException.class, () -> ScoringFunction.valueOf("unknown"));
  }

  @Test
  void firstConformer() throws Exception {
    var m = ring(6);
    var refs = references(m);
    assertEquals(2, refs.length);
    for (var function : ScoringFunction.values()) {
      var one = refine(m, function, 1);
      var all = refine(m, function, 3);
      assertArrayEquals(one.xyz, all.xyz, 1e-8);
      double delta = one.internal - refs[0];
      assertTrue(delta > 20);
      assertEquals(all.internal - Math.min(refs[0], refs[1]), all.score, 1e-7);
      assertEquals(PIN ? 0 : delta, one.score, 1e-7);
    }
  }

  @Test
  void lowerFourthConformer() throws Exception {
    var m = ring(8);
    var refs = references(m);
    assertTrue(refs.length > 4);
    double prior = Arrays.stream(refs, 0, 3).min().orElseThrow();
    assertTrue(refs[3] < prior - 1);
    var four = refine(m, ScoringFunction.CHEMPLP, 4);
    var five = refine(m, ScoringFunction.CHEMPLP, 5);
    assertArrayEquals(four.xyz, five.xyz, 1e-8);
    assertEquals(five.internal - Math.min(refs[3], refs[4]), five.score, 1e-7);
    assertEquals(four.internal - (PIN ? prior : refs[3]), four.score, 1e-7);
  }

  @Test
  void contactAndRestraint() throws Exception {
    var m = ring(5);
    // With the receptor far away refinement leaves the relaxed, unbound pose in the input frame.
    var start = refine(m, ScoringFunction.CHEMPLP, 2);
    var rec = remote();
    rec.translate(-30, 0, 5);
    var engine = new DockingEngine(rec, m, 1, 2, 8, ScoringFunction.CHEMPLP);
    double previous = 0;
    for (double d : new double[] {0, .2, 1.5}) {
      var v = new double[start.xyz.length];
      double score = engine.refineNativePose(d, v);
      double contact = 0, penalty = 0;
      for (int i = 0; i < m.getAtoms(); i++) {
        int j = 3 * i;
        var p = new Coordinates(v[j], v[j + 1], v[j + 2]);
        double r = p.distance(rec.getAtomCoordinates(0));
        assertTrue(r > 3.6 && r < 5.5);
        contact -= .4 * Math.min(1, 5.5 - r);
        var origin = new Coordinates(start.xyz[j], start.xyz[j + 1], start.xyz[j + 2]);
        penalty += 25 * Math.pow(Math.max(0, p.distance(origin) - d), 2);
      }
      if (d < 1) assertTrue(penalty > 0);
      else {
        assertEquals(0, penalty);
        assertEquals(-2, contact, 1e-10);
      }
      assertEquals(contact + penalty, score, 1e-10);
      assertTrue(score < previous);
      previous = score;
    }
  }

  @Test
  void rotationAndTranslationRestraints() {
    var m = ring(6);
    var grid = new MoleculeGrid(m, .5, new Coordinates(8, 8, 8));
    var pose =
        new LigandPose(
            new Conformer(m),
            new ChemPLP(new Molecule3D(remote()), Set.of(), grid),
            ff(new StereoMolecule(m)).getTotalEnergy());
    assertEquals(6, pose.getState().length);
    pose.addPositionalConstraints(.5);
    for (double t : new double[] {-.8, 0, .1, .7}) {
      for (double z : new double[] {0, .5, .75}) {
        double[] state = {0, 0, z, 0, 0, t};
        pose.setState(state);
        // Each heavy atom sweeps the same chord. The translation is normal to that chord.
        double distance = Math.hypot(2 * 1.53 * Math.sin(t / 2), z);
        double expected = 6 * 25 * Math.pow(Math.max(0, distance - .5), 2);
        assertEquals(expected, pose.getFGValue(new double[6]), 1e-10);
        assertArrayEquals(state, pose.getState());
      }
    }
    pose.removeConstraints();
    assertEquals(0, pose.getFGValue(new double[6]), 1e-12);
    pose.setState(new double[6]);
    assertArrayEquals(xyz(m), pose.getCartState(), 1e-12);
  }

  @Test
  void replacementInput() {
    var parser = new SmilesParser();
    var neutral = parser.parseMolecule("C[NH2]");
    var charged = parser.parseMolecule("C[NH3+]");
    var pose = new StereoMolecule(neutral);
    pose.getAtomCoordinates(1).set(1, 1, .5);
    var result = new DockingResult(neutral, pose, -1.5, Map.of("PLP", -1.5));
    result.setInput(charged);
    assertSame(charged, result.getInput());
    assertSame(pose, result.getPose());
    var copy = DockingResult.decode(result.encode());
    assertEquals(charged.getIDCode(), copy.getInput().getIDCode());
    assertEquals(neutral.getIDCode(), copy.getPose().getIDCode());
    assertNotEquals(copy.getInput().getIDCode(), copy.getPose().getIDCode());
    assertEquals(-1.5, copy.getScore());
    assertEquals(result.getContributions(), copy.getContributions());
  }
}
