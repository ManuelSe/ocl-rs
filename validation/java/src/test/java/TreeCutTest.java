import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.*;
import com.actelion.research.chem.descriptor.pharmacophoretree.*;
import com.actelion.research.chem.descriptor.pharmacophoretree.PharmacophoreTree.BiGramInt;
import com.actelion.research.chem.descriptor.pharmacophoretree.TreeMatcher.*;
import com.actelion.research.util.BurtleHasher;
import java.util.*;
import org.junit.jupiter.api.Test;

class TreeCutTest {
  private static final boolean PIN = true;

  private static StereoMolecule mol(String s) {
    var m = new SmilesParser().parseMolecule(s);
    m.ensureHelperArrays(Molecule.cHelperRings);
    return m;
  }

  private static PharmacophoreNode node(int atom) {
    int[] f = new int[6];
    f[atom % 6] = 1;
    return new PharmacophoreNode(List.of(atom), f, List.of(1.0), List.of(1.0), 0);
  }

  private static PharmacophoreTree tree(int n, int[]... edges) {
    var nodes = new ArrayList<PharmacophoreNode>();
    for (int i = 0; i < n; i++) nodes.add(node(i));
    return new PharmacophoreTree(nodes, Arrays.asList(edges));
  }

  @Test
  void branchWalk() {
    var t = tree(5, new int[] {0, 1}, new int[] {1, 2}, new int[] {3, 1}, new int[] {2, 4});
    var bfs = new ArrayList<Integer>();
    var parents = new ArrayList<Integer>();
    t.treeWalkBFS(1, 0, bfs, parents);
    assertEquals(List.of(0, 1, 2, 3), bfs);
    assertEquals(List.of(-1, 0, 0, 1), parents);
    assertEquals(List.of(t.getNodes().get(3), t.getNodes().get(1)), t.getNodes(List.of(3, 1)));
    var cuts = t.getExtensionCuts(bfs, parents);
    assertEquals(3, cuts.size());
    assertArrayEquals(new int[] {0, 1, 1, -1}, cuts.getFirst());
    var children = new ArrayList<List<Integer>>();
    var paths = new ArrayList<List<Integer>>();
    var heads = new ArrayList<Integer>();
    var ext = new HashSet<Integer>();
    var keys = new ArrayList<Integer>();
    var dirs = new ArrayList<Integer>();
    t.enumerateExtensionCutFull(
        1, cuts.getFirst(), bfs, parents, children, paths, heads, ext, keys, dirs);
    assertEquals(Set.of(1), ext);
    assertEquals(List.of(2, 3), heads);
    assertEquals(List.of(1, 2), keys);
    assertEquals(List.of(PharmacophoreTree.CUT_RIGHT, PharmacophoreTree.CUT_LEFT), dirs);
    assertEquals(List.of(List.of(1, 3), List.of(2)), children);
    assertEquals(List.of(List.of(-1, 1), List.of(-1)), paths);
  }

  @Test
  void fastPartition() {
    var descriptor = new DescriptorHandlerPTree();
    int count = 0;
    for (var t :
        List.of(
            tree(5, new int[] {0, 1}, new int[] {1, 2}, new int[] {3, 1}, new int[] {2, 4}),
            descriptor.createDescriptor(mol("CCO")),
            descriptor.createDescriptor(mol("CCN(CC)CCO")))) {
      for (int e = 0; e < t.getEdges().size(); e++) {
        var edge = t.getEdges().get(e);
        for (int d = 0; d < 2; d++) {
          int head = edge[d], other = edge[1 - d];
          var bfs = new ArrayList<Integer>();
          var parents = new ArrayList<Integer>();
          t.treeWalkBFS(head, e, bfs, parents);
          // Walk the remaining edges from the head, keeping cut-off branches separate.
          for (var cut : t.getExtensionCuts(bfs, parents)) {
            var expected = new HashSet<Integer>();
            var rest = new HashSet<Integer>();
            expected.add(head);
            for (int i = 1; i < bfs.size(); i++) {
              var step = t.getEdges().get(bfs.get(i));
              int next = expected.contains(step[0]) || rest.contains(step[0]) ? step[1] : step[0];
              (cut[i] == 0 ? expected : rest).add(next);
            }
            var full = new HashSet<Integer>();
            t.enumerateExtensionCutFull(
                head,
                cut,
                bfs,
                parents,
                new ArrayList<>(),
                new ArrayList<>(),
                new ArrayList<>(),
                full,
                new ArrayList<>(),
                new ArrayList<>());
            assertEquals(expected, full);
            assertFalse(expected.contains(other));
            assertFalse(rest.contains(other));
            var fast = new HashSet<Integer>();
            var source = new HashSet<Integer>();
            t.enumerateExtensionCutFast(head, cut, bfs, fast, source);
            assertEquals(rest, source);
            if (PIN) expected.add(other);
            assertEquals(expected, fast);
            count++;
          }
        }
      }
    }
    assertTrue(count > 30);
  }

  @Test
  void subtreesAndSplits() {
    var t = tree(3, new int[] {0, 1}, new int[] {1, 2});
    var all = t.getAllSubtrees();
    assertEquals(5, all.size());
    assertEquals(
        Set.of(Set.of(0), Set.of(1), Set.of(2), Set.of(0, 1), Set.of(1, 2)), new HashSet<>(all));
    var splits = new TreeMatcher(t, t).findInitialSplits();
    assertEquals(5, splits.length);
    assertEquals(
        Set.of(List.of(0, 0), List.of(1, 2)),
        Set.of(List.of(splits[0][0], splits[0][1]), List.of(splits[1][0], splits[1][1])));
    double[] priorities = new double[3];
    int[][] pairs = new int[3][2];
    TreeUtils.retrieveHighestValuesFrom2DArray(
        new double[][] {{0.1, 0.8, 0.4}, {0.7, 0.9, 0.3}}, priorities, pairs);
    assertArrayEquals(new double[] {-0.9, -0.8, -0.7}, priorities);
    assertArrayEquals(new int[][] {{1, 1}, {0, 1}, {1, 0}}, pairs);
  }

  @Test
  void weighting() {
    var a = new FeatureMatch(new int[][] {{0}, {0}});
    a.calculate(List.of(node(0)), List.of(node(0)));
    assertEquals(1, a.getSim());
    a.setSizes(new double[] {0.5, 0.5});
    var b = new FeatureMatch(new int[][] {{1}, {1}});
    b.setSizes(new double[] {2, 1});
    b.setSim(0.25);
    var first = new TreeMatching();
    first.addFeatureMatch(a);
    first.calculate();
    var second = new TreeMatching();
    second.addFeatureMatch(b);
    second.calculate();
    assertEquals(1, first.getSim());
    assertEquals(0.25, second.getSim());
    first.addMatching(second);
    first.calculate();
    assertEquals(2.5, first.getSize1());
    assertEquals(1.5, first.getSize2());
    assertEquals((1 + 3 * 0.25) / 4, first.getSim());
    assertEquals(1, second.getMatches().size());
  }

  @Test
  void sharedRingAtom() {
    var m = mol("C1CC12CC2");
    var rings = m.getRingSet();
    assertEquals(2, rings.getSize());
    int center = -1;
    for (int atom = 0; atom < m.getAtoms(); atom++) {
      var smallest = PharmacophoreTreeGenerator.getSmallestRingsOfAtom(rings, atom);
      if (m.getConnAtoms(atom) == 4) {
        assertEquals(List.of(0, 1), smallest);
        center = atom;
      } else assertEquals(1, smallest.size());
    }
    assertTrue(center >= 0);
    var nodes = new ArrayList<PharmacophoreNode>();
    var map = new HashMap<Integer, List<Integer>>();
    for (int r = 0; r < 2; r++) {
      var atoms = Arrays.stream(rings.getRingAtoms(r)).boxed().toList();
      PharmacophoreTreeGenerator.addNode(
          new PharmacophoreNode(atoms, new int[6], List.of(1., 1., 1.), List.of(1., 1., 1.), 0),
          nodes,
          map);
    }
    assertEquals(List.of(0, 1), map.get(center));
    assertEquals(5, map.size());
  }

  private static class Walk extends Graph {
    Set<Integer> visited = new HashSet<>();

    Walk(Map<Integer, List<Integer>> adjacency) {
      super(adjacency);
    }

    @Override
    public void bccutil(int u, int[] disc, int[] low, LinkedList<Edge> stack, int[] parent) {
      assertTrue(visited.add(u));
      super.bccutil(u, disc, low, stack, parent);
    }
  }

  @Test
  void graphBlocks() {
    var edge = new BiGramInt(new int[] {0, 1}, 2);
    assertTrue(edge.equals(new BiGramInt(1, 0)));
    assertFalse(edge.equals(null));
    assertFalse(edge.equals(new BiGramInt(1, 2)));
    var bonds =
        List.of(edge, new BiGramInt(1, 2), new BiGramInt(2, 0), new BiGramInt(new int[] {2, 3}));
    var adjacency = TreeUtils.getAdjacencyList(5, bonds.stream().map(b -> b.edge).toList());
    assertEquals(List.of(1, 0, 3), adjacency.get(2));
    assertTrue(adjacency.get(4).isEmpty());
    var orders = TreeUtils.getAdjacencyListWithBondOrders(5, bonds);
    assertEquals(Map.of(1, 2, 2, 1), orders.get(0));
    assertEquals(2, orders.get(1).get(0));
    assertTrue(orders.get(4).isEmpty());
    var graph = new Walk(adjacency);
    var blocks = new HashSet<Set<BiGramInt>>();
    for (var block : graph.bcc()) {
      var set = new HashSet<BiGramInt>();
      for (var pair : block) assertTrue(set.add(new BiGramInt(pair)));
      assertTrue(blocks.add(set));
    }
    assertEquals(Set.of(0, 1, 2, 3, 4), graph.visited);
    assertEquals(Set.of(Set.copyOf(bonds.subList(0, 3)), Set.of(bonds.get(3))), blocks);
  }

  private static int bit(int... bytes) {
    byte[] encoding = new byte[bytes.length];
    for (int i = 0; i < bytes.length; i++) encoding[i] = (byte) bytes[i];
    return BurtleHasher.hashlittle(encoding, 13, bytes.length) & 2047;
  }

  private static class Growth extends DescriptorHandlerAllFragmentsFP {
    Set<Integer> depths = new HashSet<>();

    @Override
    public void processOneMoreBond(int atoms, int bonds) {
      depths.add(bonds);
      super.processOneMoreBond(atoms, bonds);
    }
  }

  @Test
  void canonicalGraph() {
    var buffer = new SimpleFragmentGraph(6);
    for (String smiles : List.of("CO", "OC", "C=O", "CCC", "C1CC1")) {
      var m = mol(smiles);
      int n = m.getBonds();
      int[] order = new int[n];
      for (int i = 0; i < n; i++) order[i] = i;
      int expected =
          switch (smiles) {
            case "CO", "OC" -> bit(128, 6, 1);
            case "C=O" -> bit(128, 6, 2);
            case "CCC" -> bit(96, 6, 6, 1, 1);
            default -> bit(97, 6, 6, 1, 1, 18, 1);
          };
      assertEquals(expected, new SimpleFragmentGraph(m, order, n).createHashValue(11), smiles);
      for (int i = 0; i < n; i++) order[i] = n - 1 - i;
      buffer.set(m, order, n);
      assertEquals(expected, buffer.createHashValue(11), smiles);
    }
    var handler = new Growth();
    var fp = handler.createDescriptor(mol("C1CC1"));
    long[] expected = new long[32];
    for (int h : new int[] {bit(96, 6, 1), bit(96, 6, 6, 1, 1), bit(97, 6, 6, 1, 1, 18, 1)})
      expected[31 - h / 64] |= 1L << (h % 64);
    assertArrayEquals(expected, fp);
    assertEquals(Set.of(1, 2, 3), handler.depths);
  }

  private static StereoMolecule fresh() {
    var m = new StereoMolecule();
    m.addAtom(6);
    m.addAtom(6);
    m.addAtom(8);
    m.addBond(0, 1, Molecule.cBondTypeSingle);
    assertEquals(1, m.addBond(1, 2, Molecule.cBondTypeSingle));
    return m;
  }

  private static int direct(StereoMolecule m, int index, int path) {
    if (path == 0) return new SimpleFragmentGraph(m, new int[] {index}, 1).createHashValue(11);
    var graph =
        path == 1
            ? new SimpleFragmentGraph(1)
            : new SimpleFragmentGraph(mol("CC"), new int[] {0}, 1);
    graph.set(m, new int[] {index}, 1);
    return graph.createHashValue(11);
  }

  @Test
  void graphHelpers() {
    for (int flags :
        new int[] {0, Molecule.cHelperNeighbours, Molecule.cHelperRings, Molecule.cHelperCIP})
      for (int method = 0; method < 3; method++) {
        final int path = method;
        for (var m : List.of(fresh(), new StereoMolecule(mol("CCO")))) {
          if (flags != 0) m.ensureHelperArrays(flags);
          if (PIN && flags == 0 && path == 2)
            assertThrows(ArrayIndexOutOfBoundsException.class, () -> direct(m, 1, path));
          else if (PIN && flags < Molecule.cHelperRings)
            assertThrows(NullPointerException.class, () -> direct(m, 1, path));
          else assertEquals(bit(128, 6, 1), direct(m, 1, path));
          assertEquals(3, m.getAllAtoms());
          assertEquals(2, m.getAllBonds());
        }
        var ring = mol("c1ccccc1");
        assertTrue(ring.isDelocalizedBond(0));
        assertEquals(2, ring.getBondOrder(0));
        assertEquals(bit(96, 6, 0), direct(ring, 0, path));
        ring.deleteBond(5);
        if (flags != 0) ring.ensureHelperArrays(flags);
        assertEquals(2, ring.getBondOrder(0));
        assertEquals(
            bit(96, 6, PIN && flags < Molecule.cHelperRings ? 0 : 2), direct(ring, 0, path));
        assertEquals(5, ring.getAllBonds());
      }
  }
}
