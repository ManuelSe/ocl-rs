import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.descriptor.flexophore.*;
import com.actelion.research.chem.descriptor.flexophore.generator.*;
import com.actelion.research.chem.descriptor.flexophore.redgraph.SubGraphIndices;
import com.actelion.research.chem.interactions.statistics.InteractionAtomTypeCalculator;
import java.util.*;
import org.junit.jupiter.api.Test;

class FlexophoreCreationTest {
  private static final boolean PIN = true;
  private static final double EPS = 1e-10;

  private static Molecule3D mol(String s) {
    var m = new Molecule3D(new SmilesParser().parseMolecule(s));
    m.ensureHelperArrays(Molecule.cHelperRings);
    return m;
  }

  private static SubGraphIndices group(int... i) {
    return new SubGraphIndices(i);
  }

  private static List<String> groups(List<SubGraphIndices> g) {
    return g.stream()
        .map(s -> Arrays.toString(Arrays.stream(s.getAtomIndices()).sorted().toArray()))
        .sorted()
        .toList();
  }

  private static int node(MolDistHistViz v, int... atoms) {
    for (int i = 0; i < v.getNumPPNodes(); i++) {
      int[] actual = v.getNode(i).getArrayIndexOriginalAtoms();
      Arrays.sort(actual);
      if (Arrays.equals(atoms, actual)) return i;
    }
    throw new AssertionError(Arrays.toString(atoms));
  }

  private static void xyz(Coordinates c, double x, double y, double z) {
    assertArrayEquals(new double[] {x, y, z}, new double[] {c.x, c.y, c.z}, EPS);
  }

  private static byte[] spike(int bin) {
    byte[] out = new byte[80];
    out[bin] = 100;
    return out;
  }

  @Test
  void filters() {
    var creator = new CreatorMolDistHistViz();
    var m = mol("NCCO");
    assertEquals(List.of("[0]", "[3]"), groups(creator.getSubGraphIndices(m)));
    var indices = List.of(group(0, 1), group(1), group(1, 2), group(2, 3));
    var filtered = CreatorMolDistHistViz.handleCarbonConnected2Hetero(indices, m);
    assertEquals(List.of("[0]", "[1, 2]", "[3]"), groups(filtered));
    assertEquals(2, indices.getFirst().getNumIndices());
    var all = List.of(group(0, 1, 2, 3, 4, 5, 6), group(0));
    assertEquals(
        List.of("[1, 2, 3, 4, 5, 6]"),
        groups(creator.removeExoCyclicElectronPoorN(all, mol("Nc1cncnc1"))));
    assertEquals(groups(all), groups(creator.removeExoCyclicElectronPoorN(all, mol("Nc1ccccc1"))));
  }

  @Test
  void placeholdersAndMasks() {
    var creator = new CreatorMolDistHistViz();
    var m = mol("NCC(O)CN");
    var all = creator.createWithoutCoordinates(m);
    assertEquals(3, all.getNumPPNodes());
    byte[] uniform = new byte[80];
    Arrays.fill(uniform, (byte) 1);
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < i; j++) assertArrayEquals(uniform, all.getDistHist(i, j));
    var masked = creator.createWithoutCoordinates(m, new int[] {5, 0});
    assertEquals(2, masked.getNumPPNodes());
    assertNotEquals(node(masked, 0), node(masked, 5));
    var explicit = CreatorMolDistHistViz.createWithoutCoordinates(List.of(group(5), group(0)), m);
    assertArrayEquals(uniform, explicit.getDistHist(0, 1));
    var phenol = mol("c1ccccc1O");
    var partial = creator.createWithoutCoordinates(phenol, new int[] {0, 1, 2, 3, 4, 6});
    assertEquals(1, partial.getNumPPNodes());
    assertEquals(0, node(partial, 6));
  }

  @Test
  void fragmentCenters() {
    var m = mol("NCCO");
    InteractionAtomTypeCalculator.setInteractionTypes(m);
    var points =
        List.of(new MultCoordFragIndex(new int[] {0, 1}), new MultCoordFragIndex(new int[] {2, 3}));
    m.getAtomCoordinates(0).set(0, 2, 3);
    m.getAtomCoordinates(1).set(2, 2, 3);
    m.getAtomCoordinates(2).set(4, 5, 3);
    m.getAtomCoordinates(3).set(4, 7, 3);
    CreatorMolDistHistViz.calcFragmentCenter(m, points);
    xyz(points.getFirst().getCoordinates().getFirst(), 1, 2, 3);
    xyz(points.getLast().getCoordinates().getFirst(), 4, 6, 3);
    var augmented = CreatorMolDistHistViz.createPharmacophorePoints(m, points);
    assertEquals(4, m.getAllAtoms());
    assertEquals(8, augmented.getAllAtoms());
    for (int i = 0; i < 4; i++) {
      assertEquals(Integer.toString(i), augmented.getAtomChainId(i + 4));
      assertArrayEquals(i < 2 ? new int[] {0, 1} : new int[] {2, 3}, augmented.getPPP(i + 4));
      assertEquals(m.getAtomicNo(i), augmented.getAtomicNo(i + 4));
      assertEquals(m.getInteractionAtomType(i), augmented.getInteractionAtomType(i + 4));
      assertTrue((augmented.getAtomFlags(i + 4) & ConstantsFlexophore.FLAG_CENTER_ATOM) != 0);
      xyz(augmented.getAtomCoordinates(i + 4), i < 2 ? 1 : 4, i < 2 ? 2 : 6, 3);
    }
    var v = CreatorMolDistHistViz.create(points, augmented);
    assertArrayEquals(spike(10), v.getDistHist(node(v, 0, 1), node(v, 2, 3)));
    m.getAtomCoordinates(0).set(0, 2, 7);
    CreatorMolDistHistViz.calcFragmentCenter(m, points);
    xyz(points.getFirst().getCoordinates().getLast(), 1, 2, 5);
    xyz(points.getFirst().getCoordinates().getFirst(), 1, 2, 3);
    xyz(v.getNode(node(v, 0, 1)).getCoordinates(), 1, 2, 3);
  }

  @Test
  void suppliedGeometry() {
    var creator = new CreatorMolDistHistViz();
    var m = mol("NCC(O)CN");
    m.getAtomCoordinates(0).set(-2, 1, 7);
    m.getAtomCoordinates(3).set(1, 1, 7);
    m.getAtomCoordinates(5).set(-2, 1, 11);
    var v = creator.createFromGivenConformation(m);
    int a = node(v, 0), b = node(v, 3), c = node(v, 5);
    assertArrayEquals(spike(6), v.getDistHist(a, b));
    assertArrayEquals(spike(8), v.getDistHist(c, a));
    assertArrayEquals(spike(10), v.getDistHist(b, c));
    v.calculate();
    assertEquals(3, v.getNumHeteroNodes());
    assertEquals(0, v.getNumCExclusiveNodes());
    var compact = v.getMolDistHist();
    assertEquals(5, MolDistHist.getNumBytesEntry());
    for (IMolDistHist graph : List.<IMolDistHist>of(v, compact)) {
      assertEquals(0, graph.getNumMandatoryPharmacophorePoints());
      assertFalse(graph.isMandatoryPharmacophorePoint(a));
      assertEquals(1, graph.getWeightPharmacophorePoint(a));
      byte[] target = new byte[80];
      assertSame(target, graph.getDistHist(c, b, target));
      assertArrayEquals(spike(10), target);
    }
    xyz(m.getAtomCoordinates(5), -2, 1, 11);
    m.getAtomCoordinates(5).set(0, 0, 0);
    xyz(v.getNode(c).getCoordinates(), -2, 1, 11);
  }

  // The end groups rotate around the x axis. Their axial separation is always 2.5.
  private static Conformer pose(Molecule3D m, int y, int z) {
    var c = new Conformer(m);
    c.getCoordinates(0).set(-.5, 1.25, 0);
    c.getCoordinates(1).set(0, 0, 0);
    c.getCoordinates(2).set(1.5, 0, 0);
    c.getCoordinates(3).set(2, 1.25 * y, 1.25 * z);
    return c;
  }

  @Test
  void suppliedEnsemble() {
    var creator = new CreatorMolDistHistViz();
    var m = mol("NCCO");
    var set = new ConformerSet();
    set.add(pose(m, 1, 0));
    set.add(pose(m, 0, 1));
    set.add(pose(m, -1, 0));
    set.add(pose(m, 0, -1));
    byte[] expected = new byte[80];
    expected[5] = 25;
    expected[6] = 50;
    expected[7] = 25;
    MolDistHistViz baseline = null;
    for (int stage = 0; stage < 3; stage++) {
      var v = creator.createFromConformerSet(set);
      int a = node(v, 0), b = node(v, 3);
      assertArrayEquals(expected, v.getDistHist(a, b));
      for (int i : new int[] {0, 3}) {
        var p = set.getFirst().getCoordinates(i);
        xyz(v.getNode(node(v, i)).getCoordinates(), p.x, p.y, p.z);
        var last = set.getLast().getCoordinates(i);
        xyz(m.getAtomCoordinates(i), last.x, last.y, last.z);
      }
      if (stage == 0) {
        baseline = v;
        Collections.reverse(set);
      } else {
        assertTrue(baseline.equals(v));
        assertTrue(baseline.getMolDistHist().equals(v.getMolDistHist()));
      }
      if (stage == 1)
        for (var pose : set)
          for (int i = 0; i < 4; i++) {
            var p = pose.getCoordinates(i);
            p.set(5 + p.z, -7 + p.x, 3 + p.y);
          }
    }
    var one = creator.createFromGivenConformation(set.getFirst().toMolecule(null));
    assertFalse(baseline.equals(one));
    assertFalse(baseline.getMolDistHist().equals(one.getMolDistHist()));
  }

  @Test
  void histogramEndpoints() {
    var m = mol("NCCO");
    var creator = new CreatorMolDistHistViz();
    m.getAtomCoordinates(0).set(0, 0, 0);
    for (double d : new double[] {.25, Math.nextDown(.5), .5, Math.nextUp(.5), 39.75, 40}) {
      m.getAtomCoordinates(3).set(0, 0, d);
      IMolDistHist v = creator.createFromGivenConformation(m);
      int bin = d < .5 ? 0 : d < 1 ? 1 : 79;
      assertArrayEquals(spike(bin), v.getDistHist(0, 1, new byte[80]));
      if (bin == 0) assertEquals(0, v.getRelMaxDistInHist(0, 1));
    }
    m.getAtomCoordinates(3).set(0, 0, Math.nextUp(40.0));
    assertThrows(RuntimeException.class, () -> creator.createFromGivenConformation(m));
    var left = new MultCoordFragIndex(new int[] {0});
    var right = new MultCoordFragIndex(new int[] {3});
    left.addCoord(new Coordinates());
    assertThrows(RuntimeException.class, () -> MultCoordFragIndex.getDistHist(left, right));
  }

  @Test
  void generatedGeometry() throws Exception {
    assertSame(CreatorMolDistHistViz.getInstance(), CreatorMolDistHistViz.getInstance());
    var creator = new CreatorMolDistHistViz();
    creator.setThreadMaster(() -> false);
    var m = mol("NCCO");
    var single = creator.createMultipleConformations(m, 1);
    assertNull(creator.getRecentException());
    assertTrue(creator.getPotentialConformerCount() > 1);
    assertTrue(creator.isOnlyOneConformer());
    var coords = creator.getCoordinates();
    assertEquals(4, coords.size());
    var p = coords.getFirst();
    var q = coords.getLast();
    double distance = Math.hypot(Math.hypot(p.x - q.x, p.y - q.y), p.z - q.z);
    assertArrayEquals(spike((int) (distance * 2)), single.getDistHist(0, 1));
    xyz(single.getNode(node(single, 3)).getCoordinates(), q.x, q.y, q.z);
    var direct = new CreatorMolDistHistViz().createMultipleConformationsWithoutStandardizer(m, 1);
    assertArrayEquals(single.getDistHist(0, 1), direct.getDistHist(0, 1));
    assertThrows(
        ExceptionConformationGenerationFailed.class,
        () -> creator.createConformations(m, List.of(), 0));
    var full = new CreatorMolDistHistViz().create(m);
    var other = new CreatorMolDistHistViz();
    var pending = other.createWithoutCoordinates(m);
    other.addFlexophoreDistanceHistograms(pending);
    assertArrayEquals(full.getDistHist(0, 1), pending.getDistHist(0, 1));
    int sum = 0;
    for (byte b : pending.getDistHist(0, 1)) sum += b;
    assertTrue(sum >= 99 && sum <= 101);
  }

  @Test
  void generationControl() {
    var g = new ConformerGeneratorStageTries(2);
    var m = mol("NCCO");
    int n = m.getAtoms();
    assertTrue(g.setMolecule(m));
    assertEquals(0, g.getInitializationStage());
    assertTrue(g.canIncrementInitializationStage());
    assertTrue(g.getPotentialConformerCount() > 1);
    assertNull(g.getRecentException());
    var buffer = new ArrayList<>(List.of(new Coordinates(99, 99, 99)));
    assertTrue(g.generateConformerAndSetCoordinates(n, m, buffer));
    assertEquals(n, buffer.size());
    for (int i = 0; i < n; i++) {
      var p = m.getAtomCoordinates(i);
      assertNotSame(p, buffer.get(i));
      xyz(buffer.get(i), p.x, p.y, p.z);
    }
  }

  // flexogen-001
  @Test
  void optionalOutputAndCancellation() {
    assertAll(
        FlexophoreCreationTest::optionalOutput,
        () -> retry(0),
        () -> retry(1),
        () -> retry(2),
        FlexophoreCreationTest::stopCreator,
        FlexophoreCreationTest::stopHistogram);
  }

  private static void optionalOutput() {
    var g = new ConformerGeneratorStageTries(2);
    var m = mol("NCCO");
    int n = m.getAtoms();
    assertTrue(g.setMolecule(m));
    if (PIN)
      assertThrows(
          NullPointerException.class, () -> g.generateConformerAndSetCoordinates(n, m, null));
    else {
      assertTrue(g.generateConformerAndSetCoordinates(n, m, null));
      var standard = new ConformerGeneratorStageTries(2);
      var control = mol("NCCO");
      assertTrue(standard.setMolecule(control));
      var buffer = new ArrayList<Coordinates>();
      assertTrue(standard.generateConformerAndSetCoordinates(n, control, buffer));
      for (int i = 0; i < n; i++) {
        var point = buffer.get(i);
        xyz(m.getAtomCoordinates(i), point.x, point.y, point.z);
      }
    }
  }

  private static void retry(int mode) {
    var trials = new ConformerGeneratorStageTries(2);
    var input = mol("NCCO");
    int n = input.getAtoms();
    assertTrue(trials.setMolecule(input));
    trials.setThreadMaster(() -> true);
    if (mode == 1) trials.injectNewSeed();
    if (mode == 2) {
      assertEquals(PIN, trials.incrementInitializationStage());
      assertEquals(1, trials.getInitializationStage());
    }
    var out = new ArrayList<Coordinates>();
    assertEquals(PIN, trials.generateConformerAndSetCoordinates(n, input, out));
    assertEquals(PIN ? n : 0, out.size());
    trials.setThreadMaster(null);
    trials.resetInitializationStage();
    assertEquals(0, trials.getInitializationStage());
    var fresh = mol("NCCO");
    assertTrue(trials.setMolecule(fresh));
    assertTrue(trials.generateConformerAndSetCoordinates(n, fresh, out));
  }

  private static void stopCreator() throws Exception {
    var creator = new CreatorMolDistHistViz();
    assertNotNull(creator.createMultipleConformations(mol("NCCO"), 1));
    creator.setThreadMaster(() -> true);
    var result = creator.createMultipleConformations(mol("NCCO"), 1);
    assertEquals(PIN, result != null);
    assertEquals(PIN ? 4 : 0, creator.getCoordinates().size());
    assertEquals(PIN, creator.isOnlyOneConformer());
    creator.setThreadMaster(null);
    assertNotNull(creator.createMultipleConformations(mol("NCCO"), 1));
  }

  private static void stopHistogram() {
    var fill = new CreatorMolDistHistViz();
    var pending = fill.createWithoutCoordinates(mol("NCCO"));
    var before = pending.getDistHist(0, 1);
    fill.setThreadMaster(() -> true);
    fill.addFlexophoreDistanceHistograms(pending);
    assertEquals(PIN, !Arrays.equals(before, pending.getDistHist(0, 1)));
  }
}
