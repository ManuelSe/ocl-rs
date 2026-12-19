import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.forcefield.mmff.ForceFieldMMFF94;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.conf.gen.*;

class EnsembleTest {
  record Sample(
      String id, String smiles, int[] atoms, int hydrogens, int rotors, String relation) {}

  record Protocol(
      int version,
      String pin,
      String format,
      String[] units,
      String atomOrder,
      long seed,
      int draws,
      double familyError,
      double equivalenceMargin,
      long[] strategySeeds,
      int[] strategies,
      int maxTorsionSets,
      int maxReturned,
      Sample[] cases) {}

  record Frame(
      double[][] xyz,
      double minSeparation,
      Double torsion,
      Double volume,
      Double energy,
      Double relaxed) {}

  static Protocol protocol() throws Exception {
    Protocol p =
        Runner.JSON.fromJson(
            Files.readString(Path.of("../ensembles/protocol.json")), Protocol.class);
    assertEquals(1, p.version);
    assertEquals(Runner.SHA, p.pin);
    assertEquals(7, p.cases.length);
    assertEquals(8, Arrays.stream(p.strategySeeds).distinct().count());
    assertArrayEquals(new int[] {1, 2, 3, 4}, p.strategies);
    return p;
  }

  static double[] sub(double[] a, double[] b) {
    return new double[] {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
  }

  static double dot(double[] a, double[] b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  }

  static double determinant(double[] a, double[] b, double[] c) {
    return a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0]);
  }

  static double[][] coords(Conformer c) {
    double[][] xyz = new double[c.getSize()][3];
    for (int i = 0; i < xyz.length; i++) {
      xyz[i] = new double[] {c.getX(i), c.getY(i), c.getZ(i)};
      for (double x : xyz[i]) assertTrue(Double.isFinite(x));
    }
    return xyz;
  }

  static double volume(double[][] p) {
    return determinant(sub(p[0], p[4]), sub(p[2], p[4]), sub(p[3], p[4])) / 6;
  }

  static double[] project(double[] v, double[] axis) {
    double f = dot(v, axis) / dot(axis, axis);
    for (int i = 0; i < 3; i++) v[i] -= axis[i] * f;
    return v;
  }

  static double torsion(Conformer c, double[][] p) {
    double[] axis = sub(p[2], p[1]),
        front = project(sub(p[0], p[1]), axis),
        rear = project(sub(p[3], p[2]), axis);
    double norm = Math.sqrt(dot(front, front) * dot(rear, rear));
    double angle = c.calculateTorsion(new int[] {0, 1, 2, 3});
    assertEquals(dot(front, rear) / norm, Math.cos(angle), 1e-10);
    assertEquals(
        determinant(rear, front, axis) / (norm * Math.sqrt(dot(axis, axis))),
        Math.sin(angle),
        1e-10);
    return angle;
  }

  static double separation(double[][] p) {
    double min = Double.POSITIVE_INFINITY;
    for (int i = 0; i < p.length; i++)
      for (int j = 0; j < i; j++) {
        var d = sub(p[i], p[j]);
        min = Math.min(min, Math.sqrt(dot(d, d)));
      }
    assertTrue(min > 0.7 && Double.isFinite(min), "collapsed geometry " + min);
    return min;
  }

  static Frame frame(Sample s, Conformer c) throws Exception {
    double[][] p = coords(c);
    double min = separation(p);
    assertEquals(s.atoms.length + s.hydrogens, c.getSize());
    Double angle = null, volume = null, energy = null, relaxed = null;
    if (s.relation.endsWith("Volume")) {
      volume = volume(p);
      assertTrue(
          volume * (s.relation.equals("positiveVolume") ? 1 : -1) > 0.1, s.id + " " + volume);
      var mirror = c.createEnantiomer();
      assertTrue(mirror.isEnantiomer());
      assertEquals(-volume, volume(coords(mirror)), 1e-10);
      assertEquals(volume, volume(coords(new Conformer(c).translate(2, 3, -5).center())), 1e-10);
    } else {
      angle = torsion(c, p);
      switch (s.relation) {
        case "sameSide" -> assertTrue(Math.cos(angle) > 0.9);
        case "oppositeSides" -> assertTrue(Math.cos(angle) < -0.9);
        case "puckered" -> assertTrue(Math.abs(Math.sin(angle)) > 0.25);
        case "staggered" -> assertTrue(Math.cos(3 * angle) < 0);
        case "diversity" -> assertTrue(Double.isFinite(angle));
        default -> fail(s.relation);
      }
    }
    if (s.rotors > 0) {
      var mol = c.toMolecule(null);
      assertNotSame(mol, c.getMolecule());
      var ff = new ForceFieldMMFF94(mol, ForceFieldMMFF94.MMFF94);
      energy = ff.getTotalEnergy();
      assertEquals(0, ff.minimise(1000, 1e-5, 1e-8), s.id);
      relaxed = ff.getTotalEnergy();
      assertTrue(Double.isFinite(energy) && Double.isFinite(relaxed) && relaxed <= energy + 1e-8);
      assertArrayEquals(p, coords(c));
    }
    return new Frame(p, min, angle, volume, energy, relaxed);
  }

  static List<Frame> sample(Protocol p, Sample s, long seed, int strategy) throws Exception {
    var m = Runner.parse(s.smiles);
    var g = new ConformerGenerator(seed, null, false);
    assertTrue(g.initializeConformers(m, strategy, p.maxTorsionSets, false), s.id);
    assertEquals(s.rotors, g.getRotatableBondCount(), s.id);
    assertEquals(s.hydrogens + s.atoms.length, m.getAllAtoms());
    for (int i = 0; i < m.getAllAtoms(); i++)
      assertEquals(i < s.atoms.length ? s.atoms[i] : 1, m.getAtomicNo(i));
    if (s.rotors > 0) {
      assertEquals(s.rotors + 1, g.getRigidFragments().length);
      assertEquals(s.rotors, g.getRotatableBonds().length);
      assertEquals(Math.pow(3, s.rotors), g.getPotentialConformerCount());
    }
    List<Frame> frames = new ArrayList<>();
    Set<String> states = new HashSet<>();
    for (int i = 0; i < p.maxReturned; i++) {
      TorsionSet[] holder = new TorsionSet[1];
      var c = g.getNextConformer(holder);
      if (c == null) break;
      if (s.rotors > 0) {
        assertNotNull(holder[0]);
        var idx = holder[0].getTorsionIndexes();
        assertEquals(s.rotors, idx.length);
        assertTrue(states.add(Arrays.toString(idx)));
      }
      frames.add(frame(s, c));
      assertEquals(frames.size(), g.getConformerCount());
    }
    assertFalse(frames.isEmpty(), s.id);
    if (s.rotors == 1) {
      assertEquals(3, frames.size());
      assertEquals(
          3,
          frames.stream()
              .map(f -> Math.cos(f.torsion) < 0 ? 0 : Math.signum(f.torsion))
              .distinct()
              .count());
    }
    if (s.rotors == 3) assertTrue(states.size() > 1);
    return frames;
  }

  static void equivalent(Protocol p, int[] bins) {
    assertEquals(p.draws, Arrays.stream(bins).sum());
    double radius = Math.sqrt(Math.log(2.0 * bins.length / p.familyError) / (2 * p.draws));
    for (int count : bins)
      assertTrue(
          Math.abs(count / (double) p.draws - 1.0 / bins.length) + radius < p.equivalenceMargin,
          Arrays.toString(bins));
  }

  static int[] histogram(Protocol p) {
    var g = new ConformerGenerator(p.seed, null, false);
    assertTrue(
        g.initializeConformers(
            Runner.parse("CCCC"),
            ConformerGenerator.STRATEGY_PURE_RANDOM,
            p.maxTorsionSets,
            false));
    var rotor = g.getRotatableBonds()[0];
    assertEquals(3, rotor.getTorsionCount());
    assertArrayEquals(
        new int[] {0, 1, 2, 3}, Arrays.stream(rotor.getTorsionAtoms()).sorted().toArray());
    int[] bins = new int[3];
    var seeds = new SplittableRandom(p.seed);
    for (int i = 0; i < p.draws; i++) {
      long seed = seeds.nextLong();
      assertNotEquals(0, seed);
      var random = new TorsionSetStrategyRandom(g, false, seed);
      var ts = random.createTorsionSet(false);
      bins[ts.getTorsionIndexes()[0]]++;
    }
    equivalent(p, bins);
    return bins;
  }

  @Test
  void uniformRawProposals() throws Exception {
    var p = protocol();
    assertArrayEquals(histogram(p), histogram(p));
    assertThrows(AssertionError.class, () -> equivalent(p, new int[] {p.draws, 0, 0}));
  }

  @Test
  void seededGeometryAndRelaxation() throws Exception {
    var p = protocol();
    ForceFieldMMFF94.initialize(ForceFieldMMFF94.MMFF94);
    for (var s : p.cases)
      for (int mode : p.strategies) {
        if (s.rotors == 0 && mode != 3) continue;
        var frames = sample(p, s, p.strategySeeds[0], mode);
        assertEquals(
            Runner.JSON.toJson(frames), Runner.JSON.toJson(sample(p, s, p.strategySeeds[0], mode)));
      }
  }

  @Test
  void coordinateControls() {
    var c = new Conformer(Runner.parse("CCCC"));
    c.setCoordinates(0, new Coordinates(0, 1, 0));
    c.setCoordinates(1, new Coordinates(0, 0, 0));
    c.setCoordinates(2, new Coordinates(1, 0, 0));
    c.setCoordinatesReplace(3, new Coordinates(1, 0, 1));
    assertEquals(-Math.PI / 2, torsion(c, coords(c)), 1e-12);
    var copy = new Conformer(c);
    copy.setZ(3, -1);
    assertEquals(Math.PI / 2, torsion(copy, coords(copy)), 1e-12);
    assertEquals(1, c.getZ(3));
    copy.setY(3, 0);
    copy.setX(3, 1);
    copy.setZ(3, 0);
    assertThrows(AssertionError.class, () -> separation(coords(copy)));
    copy.copyFrom(c);
    assertArrayEquals(coords(c), coords(copy));
    var m = c.toMolecule(null);
    copy.center();
    copy.copyFrom(m);
    assertArrayEquals(coords(c), coords(copy));
  }

  public static void main(String[] args) throws Exception {
    var p = protocol();
    ForceFieldMMFF94.initialize(ForceFieldMMFF94.MMFF94);
    System.out.println(Runner.JSON.toJson(histogram(p)));
    for (var s : p.cases)
      for (int mode : p.strategies)
        if (s.rotors > 0 || mode == 3)
          for (long seed : p.strategySeeds)
            System.out.println(
                Runner.JSON.toJson(List.of(s.id, mode, seed, sample(p, s, seed, mode))));
  }
}
