import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94;
import com.google.gson.Gson;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

public class PopulationAuditTest {
  private record Case(String id, String smiles, int heavy, int h, int hand, int side) {}
  private static final List<Case> PANEL = List.of(
      new Case("butane", "CCCC", 4, 10, 0, 0),
      new Case("alcohol-a", "C[C@H](O)CC", 5, 10, 1, 0),
      new Case("alcohol-b", "C[C@@H](O)CC", 5, 10, -1, 0),
      new Case("E-pentene", "C/C=C/CC", 5, 10, 0, -1),
      new Case("Z-pentene", "C/C=C\\CC", 5, 10, 0, 1),
      new Case("ethyl-acetate", "CCOC(=O)C", 6, 8, 0, 0),
      new Case("phenetole", "CCOc1ccccc1", 9, 10, 0, 0),
      new Case("methylcyclohexane", "CC1CCCCC1", 7, 14, 0, 0),
      new Case("cyclododecane", "C1CCCCCCCCCCC1", 12, 24, 0, 0),
      new Case("acetanilide", "CC(=O)Nc1ccccc1", 10, 9, 0, 0),
      new Case("branched-ether", "CCCOC(C)C", 7, 14, 0, 0));
  private static final int DRAWS = 1024;
  private static final Gson JSON = new Gson();

  private static ConformerGenerator generator(Case c, long seed, int mode) {
    var m = new SmilesParser().parseMolecule(c.smiles);
    var g = new ConformerGenerator(seed, null, false);
    assertNotEquals(0, seed);
    assertTrue(g.initializeConformers(m, mode, 400, false), c.id);
    assertEquals(c.heavy, m.getAtoms(), c.id);
    assertEquals(c.heavy + c.h, m.getAllAtoms(), c.id);
    return g;
  }

  private static void distances(Conformer frame) {
    var m = frame.getMolecule();
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    for (int i = 0; i < frame.getSize(); i++)
      for (int j = 0; j < i; j++) {
        double d = frame.getCoordinates(i).distance(frame.getCoordinates(j));
        boolean hydrogen = m.getAtomicNo(i) == 1 || m.getAtomicNo(j) == 1;
        if (m.getBond(i,j) >= 0)
          assertTrue(hydrogen ? d > 0.8 && d < 1.25 : d > 1.1 && d < 1.75,
              "bond " + i + "-" + j + " length " + d);
        else
          assertTrue(d > (hydrogen ? 1.05 : 1.9), "clash " + i + "-" + j + " distance " + d);
      }
  }

  // Signed projection cosine for atoms 0 and 3 viewed down bond 1-2.
  private static double cosine(Conformer c) {
    return cosine(c, 0, 1, 2, 3);
  }

  private static double cosine(Conformer c, int left, int i, int j, int right) {
    var axis = c.getCoordinates(j).subC(c.getCoordinates(i));
    var a = axis.cross(c.getCoordinates(left).subC(c.getCoordinates(i)));
    var b = axis.cross(c.getCoordinates(right).subC(c.getCoordinates(j)));
    return a.dot(b) / (a.getLength() * b.getLength());
  }

  private static void stereo(Case c, Conformer frame) {
    if (c.hand != 0) {
      var m = frame.getMolecule();
      assertEquals(8, m.getAtomicNo(2));
      int hydrogen = -1;
      for (int i = c.heavy; i < m.getAllAtoms(); i++)
        if (m.getBond(1,i) >= 0) hydrogen = i;
      assertTrue(hydrogen >= 0);
      var h = frame.getCoordinates(hydrogen);
      var a = frame.getCoordinates(0).subC(h);
      var b = frame.getCoordinates(2).subC(h);
      var d = frame.getCoordinates(3).subC(h);
      assertTrue(c.hand * a.dot(b.cross(d)) > 0.6, c.id);
    }
    if (c.side != 0) assertTrue(c.side * cosine(frame) > 0.9, c.id);
  }

  // The terminal methyl can lie opposite methyl, oxygen or H along C1-C3.
  private enum Opposite { METHYL, OXYGEN, HYDROGEN }

  private static Opposite opposite(Conformer c) {
    double methyl = cosine(c, 0, 1, 3, 4);
    double oxygen = cosine(c, 2, 1, 3, 4);
    assertTrue((methyl < -0.8 || methyl > 0.0) && (oxygen < -0.8 || oxygen > 0.0));
    assertFalse(methyl < 0 && oxygen < 0);
    return methyl < 0 ? Opposite.METHYL : oxygen < 0 ? Opposite.OXYGEN : Opposite.HYDROGEN;
  }

  private static void allRotamers(Set<Opposite> found) {
    assertEquals(EnumSet.allOf(Opposite.class), found);
  }

  private static int state(Conformer frame) {
    double cos = cosine(frame);
    assertTrue(4*cos*cos*cos - 3*cos < 0, "eclipsed");
    if (cos < 0) return 0;
    var p = frame.getCoordinates();
    return p[3].subC(p[2]).cross(p[0].subC(p[1])).dot(p[2].subC(p[1])) < 0 ? 1 : 2;
  }

  private static double[] xyz(Conformer frame) {
    double[] values = new double[frame.getSize()*3];
    for (int i = 0; i < frame.getSize(); i++) {
      values[3*i] = frame.getX(i);
      values[3*i+1] = frame.getY(i);
      values[3*i+2] = frame.getZ(i);
    }
    return values;
  }

  private record Observation(String id, long seed, int ordinal, double[] raw, double[] relaxed,
                             double initialEnergy, double finalEnergy) {}

  private static void ordering(double[] e) {
    assertTrue(e[0] < Math.min(e[1], e[2]));
    assertEquals(e[1], e[2], 1e-3);
  }

  private static List<Observation> sample(Case c, long seed) {
    var g = generator(c, seed, ConformerGenerator.STRATEGY_LIKELY_RANDOM);
    var frames = new ArrayList<Observation>();
    String expected = new SmilesParser().parseMolecule(c.smiles).getIDCode();
    var found = EnumSet.noneOf(Opposite.class);
    double[] energies = {Double.NaN, Double.NaN, Double.NaN};
    while (frames.size() < 6) {
      var frame = g.getNextConformer();
      if (frame == null) break;
      distances(frame);
      stereo(c, frame);
      double[] raw = xyz(frame);
      var m = frame.toMolecule(null);
      assertNotSame(m, frame.getMolecule());
      assertEquals(expected, m.getIDCode());
      var ff = new ForceFieldMMFF94(m, ForceFieldMMFF94.MMFF94);
      double initial = ff.getTotalEnergy();
      assertEquals(0, ff.minimise(1000, 1e-5, 1e-8), c.id);
      double energy = ff.getTotalEnergy();
      assertTrue(Double.isFinite(initial) && Double.isFinite(energy) && energy <= initial + 1e-8);
      var relaxed = new Conformer(m);
      distances(relaxed);
      stereo(c, relaxed);
      if (c.hand != 0) found.add(opposite(relaxed));
      assertEquals(expected, m.getIDCode());
      assertArrayEquals(raw, xyz(frame));
      if (c.id.equals("butane")) {
        int index = state(frame);
        assertTrue(Double.isNaN(energies[index]));
        assertEquals(index, state(relaxed));
        energies[index] = energy;
      }
      frames.add(new Observation(c.id, seed, frames.size(), raw, xyz(relaxed), initial, energy));
      assertEquals(frames.size(), g.getConformerCount());
    }
    assertTrue(frames.size() >= 2, c.id);
    if (c.hand != 0) allRotamers(found);
    if (c.id.equals("butane")) ordering(energies);
    return frames;
  }

  @Test
  void returnedAndRelaxedGeometries() {
    ForceFieldMMFF94.initialize(ForceFieldMMFF94.MMFF94);
    for (var c : PANEL) sample(c,7);
  }

  @Test
  void mirrorPreservesIntramolecularEnergy() {
    ForceFieldMMFF94.initialize(ForceFieldMMFF94.MMFF94);
    var c = PANEL.get(1);
    var frame = generator(c, 53, ConformerGenerator.STRATEGY_LIKELY_RANDOM).getNextConformer();
    var mirror = frame.createEnantiomer();
    stereo(c, frame);
    stereo(PANEL.get(2), mirror);
    var a = frame.toMolecule(null);
    var b = mirror.toMolecule(null);
    assertNotEquals(a.getIDCode(), b.getIDCode());
    assertEquals(new SmilesParser().parseMolecule(PANEL.get(2).smiles).getIDCode(), b.getIDCode());
    var fa = new ForceFieldMMFF94(a, ForceFieldMMFF94.MMFF94);
    var fb = new ForceFieldMMFF94(b, ForceFieldMMFF94.MMFF94);
    assertEquals(fa.getTotalEnergy(), fb.getTotalEnergy(), 1e-8);
  }

  @Test
  void seededMacrocycleReplay() {
    var c = PANEL.get(8);
    var first = generator(c, 53, ConformerGenerator.STRATEGY_LIKELY_RANDOM);
    var replay = generator(c, 53, ConformerGenerator.STRATEGY_LIKELY_RANDOM);
    var acrossRing = new DoubleSummaryStatistics();
    for (int i = 0; i < 4; i++) {
      var a = first.getNextConformer();
      var b = replay.getNextConformer();
      assertNotNull(a);
      assertNotNull(b);
      assertArrayEquals(xyz(a), xyz(b));
      acrossRing.accept(a.getCoordinates(0).distance(a.getCoordinates(6)));
    }
    assertTrue(acrossRing.getMax() - acrossRing.getMin() > 0.1);
  }

  private static void distribution(int[] counts) {
    assertEquals(3, counts.length);
    assertEquals(DRAWS, Arrays.stream(counts).sum());
    double radius = Math.sqrt(Math.log(6.0 / 0.01) / (2 * DRAWS));
    for (int n : counts)
      assertTrue(Math.abs(n/(double)DRAWS - 1.0/3) + radius < 0.125, Arrays.toString(counts));
  }

  @Test
  void idealButaneBasinLabels() {
    var frame = new Conformer(new SmilesParser().parseMolecule("CCCC"));
    // Exact tetrahedral bond angles and 1.5 Å bonds, viewed along +x.
    double r = Math.sqrt(2);
    frame.getCoordinates(0).set(-0.5, r, 0);
    frame.getCoordinates(1).set(0, 0, 0);
    frame.getCoordinates(2).set(1.5, 0, 0);
    var end = frame.getCoordinates(3);
    end.set(2, -r, 0);
    assertEquals(0, state(frame));
    end.set(2, r/2, Math.sqrt(1.5));
    assertEquals(1, state(frame));
    end.set(2, r/2, -Math.sqrt(1.5));
    assertEquals(2, state(frame));
    end.set(2, r, 0);
    assertThrows(AssertionError.class, () -> state(frame));
  }

  @Test
  void rejectDamagedEnsembles() {
    var c = PANEL.get(1);
    var frame = generator(c, 7, ConformerGenerator.STRATEGY_LIKELY_RANDOM).getNextConformer();
    stereo(c, frame);
    var reflected = frame.createEnantiomer();
    distances(reflected);
    assertThrows(AssertionError.class, () -> stereo(c, reflected));
    var trans = generator(PANEL.get(3), 7, ConformerGenerator.STRATEGY_LIKELY_RANDOM).getNextConformer();
    stereo(PANEL.get(3), trans);
    assertThrows(AssertionError.class, () -> stereo(PANEL.get(4), trans));
    var clashed = new Conformer(frame);
    var origin = frame.getCoordinates(1);
    var toward = frame.getCoordinates(0).subC(origin);
    double length = frame.getCoordinates(3).distance(origin);
    clashed.getCoordinates(3).set(origin.addC(toward.scaleC(length / toward.getLength())));
    assertEquals(length, clashed.getCoordinates(3).distance(origin), 1e-12);
    var caught = assertThrows(AssertionError.class, () -> distances(clashed));
    assertTrue(caught.getMessage().startsWith("clash 3-0"));
    assertThrows(AssertionError.class, () -> allRotamers(EnumSet.of(Opposite.METHYL, Opposite.HYDROGEN)));
    ordering(new double[] {0,1,1});
    assertThrows(AssertionError.class, () -> ordering(new double[] {1,0,0}));
    distribution(new int[] {341,342,341});
    assertThrows(AssertionError.class, () -> distribution(new int[] {512,256,256}));
    assertThrows(AssertionError.class, () -> distribution(new int[] {341,341,341}));
  }

  public static void stressPanel() {
    stress(20261222L, 1, 2, 3, 4, 8);
  }

  public static void holdoutPanel() {
    stress(20261223L, 1, 2);
  }

  private static void stress(long start, int... indices) {
    ForceFieldMMFF94.initialize(ForceFieldMMFF94.MMFF94);
    var seeds = new SplittableRandom(start);
    var seen = new HashSet<Long>();
    for (int i = 0; i < 64; i++) {
      long seed = seeds.nextLong();
      assertTrue(seen.add(seed));
      for (int index : indices)
        for (var f : sample(PANEL.get(index), seed)) System.out.println(JSON.toJson(f));
    }
  }

  public static void fullPanel() {
    ForceFieldMMFF94.initialize(ForceFieldMMFF94.MMFF94);
    for (var c : PANEL)
      for (long seed : new long[] {7,53,212})
        for (var f : sample(c, seed)) System.out.println(JSON.toJson(f));
    var seeds = new SplittableRandom(20261220L);
    var seen = new HashSet<Long>();
    int[] counts = new int[3];
    for (int i = 0; i < DRAWS; i++) {
      long seed = seeds.nextLong();
      assertTrue(seen.add(seed));
      var g = generator(PANEL.getFirst(), seed, ConformerGenerator.STRATEGY_PURE_RANDOM);
      var frame = g.getNextConformer();
      assertNotNull(frame);
      distances(frame);
      int bin = state(frame);
      counts[bin]++;
      System.out.println(JSON.toJson(new Object[] {seed, bin, xyz(frame)}));
    }
    distribution(counts);
    System.out.println(JSON.toJson(counts));
  }
}
