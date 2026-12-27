import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.descriptor.*;
import com.actelion.research.chem.descriptor.pharmacophoretree.*;
import java.nio.ByteBuffer;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;

class TreeDescriptorTest {
  private static final boolean PIN = true;
  private final DescriptorHandlerPTree handler = new DescriptorHandlerPTree();

  private static StereoMolecule mol(String s) throws Exception {
    var m = s.isEmpty() ? new StereoMolecule() : new SmilesParser().parseMolecule(s);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private PharmacophoreTree tree(String s) throws Exception {
    return handler.createDescriptor(mol(s));
  }

  private static int[] feature(int index) {
    int[] f = new int[6];
    f[index] = 1;
    return f;
  }

  private static PharmacophoreNode node(int i, int feature, double weight, double volume) {
    return new PharmacophoreNode(List.of(i), feature(feature), List.of(volume), List.of(weight), 0);
  }

  @Test
  void weightedFeatures() {
    // A repeated polar count contributes three copies, the two other channels one each.
    for (int a = 0; a < 729; a++)
      for (int b : new int[] {0, 1, 2, 38, 127, 323, 514, 728, a}) {
        int[] x = new int[6], y = new int[6];
        int common = 0, total = 0;
        for (int k = 0, i = a, j = b; k < 6; k++, i /= 3, j /= 3) {
          x[k] = i % 3;
          y[k] = j % 3;
          int n = k < 4 ? 3 : 1;
          common += n * Math.min(x[k], y[k]);
          total += n * (x[k] + y[k]);
        }
        double expected = total == 0 ? 0 : 2. * common / total;
        assertEquals(expected, PharmacophoreNode.calcFeatureSim(x, y));
        assertEquals(expected, PharmacophoreNode.calcFeatureSim(y, x));
      }
  }

  private static void score(double expected, PharmacophoreNode a, PharmacophoreNode b) {
    for (boolean flip : new boolean[] {false, true}) {
      var left = List.of(flip ? a : b);
      var right = List.of(flip ? b : a);
      assertEquals(expected, PharmacophoreNode.getSimilarity(left, right), 1e-14);
      assertEquals(
          expected, PharmacophoreNode.getSimilarity(List.of(0), List.of(0), left, right), 1e-14);
    }
  }

  @Test
  void stericAndLink() {
    var a = node(0, 0, 1, 4);
    score(1, a, node(1, 0, 1, 4));
    score(.3, a, node(1, 1, 1, 4));
    score(.7 + .15 * (1 + .5), a, node(1, 0, 1, 12));
    score(.7 + .15 * (2. / 3 + 1), a, node(1, 0, .5, 8));
    score(0, a, node(1, 0, .49, 8));
    var b = node(2, 1, .25, 4);
    a.setRole(PharmacophoreNode.LINK_NODE);
    b.setRole(PharmacophoreNode.LINK_NODE);
    assertTrue(a.isLinkNode());
    score(1, a, b);
    a.setRole(0);
    score(0, a, b);
    var zero =
        new PharmacophoreNode(
            List.of(), new int[0][], new double[0], PharmacophoreNode.ZERO_NODE, false, false);
    score(.3, zero, zero);
    score(0, zero, a);
  }

  @Test
  void nodeLifecycle() {
    var x =
        new PharmacophoreNode(
            List.of(0, 1), new int[][] {feature(1), feature(2)}, new double[] {4, 6}, false, false);
    assertArrayEquals(new int[] {0, 1, 1, 0, 0, 0}, x.getFunctionalities());
    assertEquals(2, x.getSize());
    x.updateWeights(Map.of(0, List.of(0, 1), 1, List.of(1)));
    assertEquals(List.of(.5, 1.), x.getWeights());
    assertEquals(1.5, x.getSize());
    x.setAtoms(List.of(7));
    x.setWeights(List.of(.25));
    x.setVolumes(List.of(12.));
    x.setFunctionalities(feature(5));
    x.calculate();
    assertEquals(.25, x.getSize());
    score(1, x, node(7, 5, .25, 12));
    assertEquals(List.of(7), x.getAtoms());
    assertEquals(List.of(.25), x.getWeights());
  }

  private static String ints(int... values) {
    var bytes = ByteBuffer.allocate(4 * values.length);
    for (int x : values) bytes.putInt(x);
    return Base64.getEncoder().encodeToString(bytes.array());
  }

  private static String real(double x) {
    return Base64.getEncoder().encodeToString(ByteBuffer.allocate(8).putDouble(x).array());
  }

  @Test
  void legacyCodec() {
    var x = node(257, 2, .25, 12.);
    String expected = String.join(",", ints(feature(2)), ints(257), real(12), real(.25), "0", "");
    assertEquals(expected, PharmacophoreNode.encode(x));
    var n = PharmacophoreNode.decode(expected);
    assertFalse(n.isRing());
    assertFalse(n.isAromatic());
    assertEquals(x.getAtoms(), n.getAtoms());
    score(1, x, n);
    assertEquals(expected, handler.encode(handler.decode(expected)));
    assertEquals(
        expected, handler.encode(handler.decode(expected.getBytes(StandardCharsets.UTF_8))));
  }

  @Test
  void flags() {
    for (boolean aromatic : new boolean[] {false, true}) {
      var n = node(0, 4, 1, 5);
      n.setRing(true);
      n.setAromatic(aromatic);
      assertTrue(n.isRing());
      assertEquals(aromatic, n.isAromatic());
      var t = new PharmacophoreTree(List.of(n), List.of());
      var s = handler.encode(t);
      for (var r : List.of(PharmacophoreNode.decode(s), handler.decode(s).getNodes().get(0))) {
        assertEquals(!PIN, r.isRing());
        assertEquals(!PIN && aromatic, r.isAromatic());
        score(1, n, r);
      }
    }
  }

  @Test
  void descriptor() {
    assertSame(DescriptorConstants.DESCRIPTOR_PTREE, handler.getInfo());
    assertSame(
        DescriptorHandlerPTree.getDefaultInstance(), DescriptorHandlerPTree.getDefaultInstance());
    assertNotSame(handler, handler.getThreadSafeCopy());
    assertEquals(handler.getInfo().version, handler.getVersion());
    assertNull(handler.decode((String) null));
    assertNull(handler.decode(""));
    assertNull(handler.decode(new byte[0]));
    for (String s : List.of("not a tree", DescriptorHandler.FAILED_STRING)) {
      assertSame(DescriptorHandlerPTree.FAILED_OBJECT, handler.decode(s));
      assertTrue(handler.calculationFailed(handler.decode(s.getBytes(StandardCharsets.UTF_8))));
    }
  }

  @Test
  void limit() throws Exception {
    var max = tree("C".repeat(40));
    assertFalse(handler.calculationFailed(max));
    assertEquals(40, max.getNodes().size());
    assertSame(DescriptorHandlerPTree.FAILED_OBJECT, tree("C".repeat(41)));
  }

  @Test
  void failureCodec() throws Exception {
    var f = tree("C".repeat(41));
    if (PIN) {
      assertThrows(StringIndexOutOfBoundsException.class, () -> handler.encode(f));
      assertThrows(NullPointerException.class, () -> handler.decode((byte[]) null));
      assertThrows(NullPointerException.class, () -> handler.calculationFailed(null));
    } else {
      assertEquals(DescriptorHandler.FAILED_STRING, handler.encode(f));
      assertEquals(DescriptorHandler.FAILED_STRING, handler.encode(null));
      assertNull(handler.decode((byte[]) null));
      assertTrue(handler.calculationFailed(null));
      assertSame(f, handler.decode(handler.encode(f)));
    }
  }

  @Test
  void emptyInput() throws Exception {
    var m = mol("");
    if (PIN) {
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> handler.createDescriptor(m));
      assertThrows(
          ArrayIndexOutOfBoundsException.class, () -> PharmacophoreTreeGenerator.generate(m));
    } else {
      for (var t : List.of(handler.createDescriptor(m), PharmacophoreTreeGenerator.generate(m))) {
        assertTrue(handler.calculationFailed(t));
        assertTrue(t.getEdges().isEmpty());
      }
    }
  }

  @Test
  void generation() throws Exception {
    var m = mol("O.CCO");
    int atoms = m.getAllAtoms();
    var t = handler.createDescriptor(m);
    assertEquals(atoms, m.getAllAtoms());
    assertEquals(3, t.getSize());
    assertEquals(2, t.getEdges().size());
    for (int i = 0; i < 3; i++) {
      var n = t.getNodes().get(i);
      assertEquals(List.of(i), n.getAtoms());
      assertArrayEquals(i == 2 ? new int[] {1, 1, 0, 0, 0, 0} : feature(5), n.getFunctionalities());
    }
    var aromatic = tree("c1ccccc1");
    var saturated = tree("C1CCCCC1");
    assertArrayEquals(
        new int[] {0, 0, 0, 0, 6, 6}, aromatic.getNodes().get(0).getFunctionalities());
    assertArrayEquals(
        new int[] {0, 0, 0, 0, 0, 6}, saturated.getNodes().get(0).getFunctionalities());
    assertEquals(1, handler.getSimilarity(aromatic, aromatic));
    double score = handler.getSimilarity(aromatic, saturated);
    assertTrue(score > .15 + .7 * 2 / 3 && score < .30 + .7 * 2 / 3);
    assertEquals(score, handler.getSimilarity(saturated, aromatic));
    assertEquals(0, handler.getSimilarity(aromatic, tree("C")));
  }

  @Test
  void fused() {
    assertDoesNotThrow(
        () -> {
          var m = mol("c1ccc2ccccc2c1");
          var map = new HashMap<Integer, List<Integer>>();
          var t = PharmacophoreTreeGenerator.generate(m, map, new ArrayList<>());
          assertEquals(10, t.getSize());
          assertEquals(2, t.getNodes().size());
          assertEquals(1, t.getEdges().size());
          assertEquals(2, map.values().stream().filter(a -> a.size() == 2).count());
          for (int a = 0; a < 10; a++) {
            double size = 0;
            for (int i : map.get(a)) {
              var n = t.getNodes().get(i);
              size += n.getWeights().get(n.getAtoms().indexOf(a));
              assertEquals(5, n.getSize());
            }
            assertEquals(1, size);
          }
        });
  }

  @Test
  void reconstruction() throws Exception {
    for (String s : List.of("C", "CCO", "c1ccc2ccccc2c1", "C1CC2(CC1)CCC2", "[U]CC[U]")) {
      var a = tree(s);
      var text = handler.encode(a);
      var b = handler.decode(text.getBytes(StandardCharsets.UTF_8));
      assertEquals(text, handler.encode(b));
      assertEquals(a.getSize(), b.getSize());
      assertEquals(a.getEdges().size(), b.getEdges().size());
      for (int i = 0; i < a.getEdges().size(); i++)
        assertArrayEquals(a.getEdges().get(i), b.getEdges().get(i));
      assertEquals(s.contains("[U]") ? 2 : 0, b.getLinkNodes());
      for (int i = 0; i < a.getNodes().size(); i++) {
        var x = a.getNodes().get(i);
        var y = b.getNodes().get(i);
        assertEquals(x.getAtoms(), y.getAtoms());
        assertEquals(x.getWeights(), y.getWeights());
        assertEquals(x.getVolumes(), y.getVolumes());
        assertArrayEquals(x.getFunctionalities(), y.getFunctionalities());
      }
    }
  }

  @Test
  void featureRefresh() throws Exception {
    var m = mol("CCO");
    var calc = new FeatureCalculator(m);
    calc.calculate();
    assertArrayEquals(new int[] {1, 1, 0, 0, 0, 0}, calc.getAtomFunctionalities()[2]);
    m.setAtomicNo(2, 6);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    calc.calculate();
    assertArrayEquals(
        PIN ? new int[] {1, 1, 0, 0, 0, 1} : feature(5), calc.getAtomFunctionalities()[2]);
    var fresh = new FeatureCalculator(m);
    fresh.calculate();
    assertArrayEquals(feature(5), fresh.getAtomFunctionalities()[2]);
    m.setAtomicNo(2, 8);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    calc.calculate();
    assertArrayEquals(new int[] {1, 1, 0, 0, 0, PIN ? 1 : 0}, calc.getAtomFunctionalities()[2]);
  }

  @Test
  void featureControl() throws Exception {
    var m = mol("CCC");
    var calc = new FeatureCalculator(m);
    for (int n = 0; n < 3; n++) {
      calc.calculate();
      for (var f : calc.getAtomFunctionalities()) assertArrayEquals(feature(5), f);
    }
  }

  @Test
  void directAndMatched() throws Exception {
    var a = tree("CCO");
    var b = tree("OCC");
    assertEquals(1, a.getDirectSim(b));
    assertEquals(1, handler.getSimilarity(a, b));
    assertEquals(1, handler.getSimilarity(b, a));
    assertTrue(handler.getSimilarity(a, tree("CCC")) < 1);
  }

  @Test
  void smallTrees() throws Exception {
    for (String s : List.of("CC", "CO", "c1ccccc1O", "c1ccc2ccccc2c1")) {
      var a = tree(s);
      var b = handler.decode(handler.encode(a));
      assertEquals(2, a.getNodes().size());
      if (PIN) assertThrows(IndexOutOfBoundsException.class, () -> handler.getSimilarity(a, b));
      else assertEquals(1, handler.getSimilarity(a, b));
    }
    var a = tree("CC");
    var b = tree("CCC");
    for (boolean swapped : new boolean[] {false, true}) {
      var left = swapped ? b : a;
      var right = swapped ? a : b;
      if (PIN)
        assertThrows(IndexOutOfBoundsException.class, () -> handler.getSimilarity(left, right));
      else {
        double score = handler.getSimilarity(left, right);
        assertTrue(score > 0 && score < 1);
      }
    }
  }

  @Test
  void repeatedMatch() throws Exception {
    var t = tree("CCO");
    var matcher = new TreeMatcher(t, t);
    var first = matcher.matchSearch();
    for (int i = 1; i <= 3; i++) {
      var next = matcher.matchSearch();
      assertEquals(1, next.getSim());
      assertEquals(PIN ? 3 + 2 * i : 3, next.getSize1());
      assertEquals(PIN ? 3 + 2 * i : 3, next.getSize2());
      assertEquals(PIN ? 2 + i : 2, first.getMatches().size());
    }
  }

  private static PharmacophoreTree star() {
    var edges = new ArrayList<int[]>();
    var nodes = new ArrayList<PharmacophoreNode>();
    for (int i = 0; i < 4; i++) {
      nodes.add(node(i, i, i == 2 ? .5 : 1, 1));
      if (i > 0) edges.add(new int[] {0, i});
    }
    return new PharmacophoreTree(nodes, edges);
  }

  @Test
  void cutControl() {
    var t = star();
    assertEquals(3.5, t.getSize());
    var a = new ArrayList<Integer>();
    var b = new ArrayList<Integer>();
    var pa = new ArrayList<Integer>();
    var pb = new ArrayList<Integer>();
    assertArrayEquals(new int[] {0, 1}, t.initialCut(PharmacophoreTree.CUT_LEFT, 0, a, pa, b, pb));
    assertEquals(List.of(0, 1, 2), a);
    assertEquals(List.of(-1, 0, 0), pa);
    assertEquals(List.of(0), b);
    assertEquals(List.of(-1), pb);
    assertEquals(Set.of(0, 2, 3), t.getNodesFromEdges(a));
    assertEquals(1, t.getSubTreeSize(b, 1));
    assertThrows(IllegalArgumentException.class, () -> t.initialCut(0, 0, a, pa, b, pb));
    t.removeNode(t.getNodes().get(1));
    assertEquals(2.5, t.getSize());
    assertEquals(2, t.getEdges().size());
    assertArrayEquals(new int[] {0, 1}, t.getEdges().get(0));
    assertArrayEquals(new int[] {0, 2}, t.getEdges().get(1));
    assertEquals(new PharmacophoreTree.BiGramInt(2, 1), new PharmacophoreTree.BiGramInt(1, 2));
    assertEquals(
        new PharmacophoreTree.BiGramInt(2, 1).hashCode(),
        new PharmacophoreTree.BiGramInt(1, 2).hashCode());
  }

  @Test
  void subtreeSize() {
    var t = star();
    for (int cut : new int[] {-1, 1})
      for (int edge = 0; edge < 3; edge++) {
        var a = new ArrayList<Integer>();
        var b = new ArrayList<Integer>();
        var heads = t.initialCut(cut, edge, a, new ArrayList<>(), b, new ArrayList<>());
        double sum = t.getSubTreeSize(a, heads[0]) + t.getSubTreeSize(b, heads[1]);
        assertEquals(PIN ? 4.5 : 3.5, sum);
      }
  }

  private static class RepeatedPath extends RuntimeException {}

  private static class Paths extends ArrayList<Set<Integer>> {
    public boolean add(Set<Integer> p) {
      if (contains(p)) throw new RepeatedPath();
      return super.add(p);
    }
  }

  @Test
  void paths() {
    var t = star();
    var p = new Paths();
    p.add(Set.of());
    if (PIN) assertThrows(RepeatedPath.class, () -> t.getPathsFromHeadNode(0, p, new HashSet<>()));
    else {
      t.getPathsFromHeadNode(0, p, new HashSet<>());
      assertEquals(List.of(Set.of(), Set.of(0), Set.of(0, 1), Set.of(0, 2), Set.of(0, 3)), p);
      p.clear();
      t.getPathsFromHeadNode(1, p, new HashSet<>(Set.of(1)));
      assertEquals(List.of(Set.of(1), Set.of(0, 1), Set.of(0, 1, 3)), p);
    }
  }

  @Test
  void blockedPaths() {
    var t = star();
    var p = new Paths();
    p.add(Set.of(9));
    t.getPathsFromHeadNode(0, p, new HashSet<>(Set.of(0, 1, 2)));
    assertEquals(List.of(Set.of(9), Set.of(0, 9)), p);
  }

  private static double retained(double radius, double x) {
    // Integral of pi*(r^2-z^2) from -r to the common plane x.
    return Math.PI * (radius * radius * (radius + x) - (x * x * x + radius * radius * radius) / 3);
  }

  @Test
  void isolatedVolume() throws Exception {
    for (String s : List.of("C", "O", "N")) {
      double r = s.equals("C") ? 1.77f : s.equals("O") ? 1.50f : 1.66f;
      assertEquals(
          4 * Math.PI * r * r * r / 3, PharmacophoreTreeGenerator.getAtomVolumes(mol(s))[0], 1e-12);
    }
  }

  @Test
  void bondedVolumes() throws Exception {
    var table = Map.of("CC", 1.5229f, "CO", 1.4074f, "OC", 1.4074f, "CN", 1.4736f, "C=O", 1.2156f);
    for (var pair : table.entrySet()) {
      var m = mol(pair.getKey());
      double d = pair.getValue();
      assertEquals(d, BondLengthSet.lookupBondLength(m, 0));
      var actual = PharmacophoreTreeGenerator.getAtomVolumes(m);
      for (int i = 0; i < 2; i++) {
        double r = VDWRadii.VDW_RADIUS[m.getAtomicNo(i)],
            other = VDWRadii.VDW_RADIUS[m.getAtomicNo(1 - i)];
        double x = d / 2 + (r - other) * (r + other) / (2 * d);
        double expected = retained(r, x);
        if (PIN) assertNotEquals(expected, actual[i], 1e-6);
        else assertEquals(expected, actual[i], 1e-12);
      }
    }
    assertEquals(PIN ? "1.0" : "1.1", handler.getVersion());
  }

  @Test
  void volumeAccess() {
    var x = node(4, 0, .25, 12.);
    for (var n : List.of(x, PharmacophoreNode.decode(PharmacophoreNode.encode(x)))) {
      assertEquals(List.of(PIN ? .25 : 12.), n.getVolumes());
      n.setVolumes(List.of(7.));
      n.calculate();
      assertEquals(List.of(PIN ? .25 : 7.), n.getVolumes());
      assertEquals(List.of(.25), n.getWeights());
      score(1, n, node(4, 0, .25, 7.));
    }
  }

  @Test
  void zeroScore() throws Exception {
    // Each of three six-membered rings is too large to match even a two-carbon branch.
    var a = tree("CCC");
    var b = tree("c1ccccc1-c1ccccc1-c1ccccc1");
    assertEquals(3, a.getSize());
    assertEquals(18, b.getSize());
    assertEquals(3, b.getNodes().size());
    for (boolean swap : new boolean[] {false, true}) {
      var x = swap ? b : a;
      var y = swap ? a : b;
      var matched = new TreeMatcher(x, y).matchSearch();
      assertEquals(PIN ? Double.NaN : 0, matched.getSim());
      assertEquals(PIN ? 0 : x.getSize(), matched.getSize1());
      assertEquals(PIN ? 0 : y.getSize(), matched.getSize2());
      assertEquals(PIN ? Float.NaN : 0, handler.getSimilarity(x, y));
    }
  }
}
