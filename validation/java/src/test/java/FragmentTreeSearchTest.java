import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.chemicalspaces.ptree.PharmTreeSynthonReactionHelper;
import com.actelion.research.chem.chemicalspaces.ptree.search.*;
import com.actelion.research.chem.chemicalspaces.ptree.search.FragmentPTreeSearch.*;
import com.actelion.research.chem.chemicalspaces.ptree.synthon.*;
import com.actelion.research.chem.descriptor.pharmacophoretree.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class FragmentTreeSearchTest {
  private static final boolean PIN = true;

  private static StereoMolecule mol(String smiles) {
    var m = new SmilesParser().parseMolecule(smiles);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static String code(String smiles) {
    return mol(smiles).getIDCode();
  }

  private static String fragmentCode(String smiles) {
    var m = mol(smiles);
    m.setFragment(true);
    return m.getIDCode();
  }

  private static PharmTreeSynthonLibrary library(String... pools) {
    var groups = new ArrayList<List<PharmTreeSynthon>>();
    for (String pool : pools) {
      var entries = new ArrayList<PharmTreeSynthon>();
      for (String smiles : pool.split(" ")) {
        var s = new PharmTreeSynthon(mol(smiles));
        s.setId(groups.size() + "." + entries.size());
        entries.add(s);
      }
      groups.add(entries);
    }
    var result = new PharmTreeSynthonLibrary(groups);
    result.setReactionID("join");
    new SynthonPharmTreeGenerator(result).processBuildingBlocks();
    return result;
  }

  private static FragmentPTreeSearch search(String smiles, PharmTreeSynthonLibrary lib, double min) {
    var query = mol(smiles);
    return new FragmentPTreeSearch(query, new DescriptorHandlerPTree().createDescriptor(query), lib, min);
  }

  private static Set<String> products(Map<String, Double> hits) {
    var result = new HashSet<String>();
    double last = 1;
    for (var e : hits.entrySet()) {
      String[] fields = e.getKey().split("____");
      assertEquals("join", fields[fields.length - 1]);
      result.add(fields[0]);
      assertTrue(e.getValue() >= 0 && e.getValue() <= last);
      last = e.getValue();
    }
    return result;
  }

  @Test
  void enumeration() {
    var lib = library("C[U] N[U]", "[U]CO [U]CN");
    var expected = Set.of(code("CCO"), code("CCN"), code("NCO"), code("NCN"));
    var task = search("CCO", lib, 0.01);
    var hits = task.search();
    assertEquals(expected, products(hits));
    assertTrue(hits.keySet().iterator().next().startsWith(code("CCO") + "____"));
    assertEquals(hits, task.search());
    var again = new LinkedHashMap<String, Double>();
    task.getHits(again);
    assertEquals(hits, again);
    var reversed = library("N[U] C[U]", "[U]CN [U]CO");
    assertEquals(expected, products(search("OCC", reversed, 0.01).search()));
    assertEquals(Set.of(code("CCO")), products(search("CCO", lib, 0.97).search()));
  }

  @Test
  void slotOrder() {
    for (String[] parts : List.of(
        new String[] {"C[U]", "[U]COC"}, new String[] {"[U]COC", "C[U]"},
        new String[] {"C[U]", "[U]CO[Np]", "[Np]C"})) {
      var hits = search("CCOC", library(parts), 0.4).search();
      assertEquals(Set.of(code("CCOC")), products(hits));
      assertEquals(PIN ? (parts.length == 2 ? 2 : 4) : 1, hits.size());
      String key = code("CCOC") + "____0.0____1.0____" + (parts.length == 3 ? "2.0____" : "") + "join";
      assertTrue(hits.containsKey(key));
    }
  }

  @Test
  void sameProductDistinctChoices() {
    var lib = library("C[U] C[U]", "[U]O");
    var hits = search("CO", lib, 0.4).search();
    assertEquals(Set.of(code("CO")), products(hits));
    for (int i = 0; i < 2; i++)
      assertTrue(hits.containsKey(code("CO") + "____0." + i + "____1.0____join"));
  }

  @Test
  void reuse() {
    var lib = library("C[U]", "[U]CO [U]CN");
    var task = search("CCO", lib, 0.1);
    var both = Set.of(code("CCO"), code("CCN"));
    assertEquals(both, products(task.search()));
    var group = lib.getSynthons().get(1);
    var removed = group.remove(1);
    assertEquals(Set.of(code("CCO")), products(search("CCO", lib, 0.1).search()));
    assertEquals(PIN ? both : Set.of(code("CCO")), products(task.search()));
    group.add(removed);
    assertEquals(both, products(task.search()));
  }

  private static PharmacophoreNode feature(int atom, int... features) {
    return new PharmacophoreNode(List.of(atom), features, List.of(1.0), List.of(1.0), 0);
  }

  private static PharmacophoreTree pair(PharmacophoreNode a, PharmacophoreNode b) {
    return new PharmacophoreTree(List.of(a, b), List.of(new int[] {0, 1}));
  }

  private static Map<String, Double> unitSearch(double cutoff) {
    var lib = library("C[U]", "O[U]");
    var pq = pair(feature(0, 0, 0, 0, 0, 0, 1), feature(1, 1, 0, 0, 0, 0, 0));
    for (int i = 0; i < 2; i++) {
      var s = lib.getSynthons().get(i).get(0);
      int u = s.getConnectorLabels().get("U");
      var link = new PharmacophoreNode(List.of(u), new int[] {1, 0, 0, 0, 0, 0},
          List.of(0.0), List.of(0.0), PharmacophoreNode.LINK_NODE);
      var f = i == 0 ? feature(1 - u, 0, 0, 0, 0, 0, 1) : feature(1 - u, 1, 1, 0, 0, 0, 0);
      s.setPharmacophoreTree(pair(link, f));
    }
    return new FragmentPTreeSearch(mol("CO"), pq, lib, cutoff).search();
  }

  @Test
  void fragmentMatching() {
    var lib = library("C[U]", "O[U]");
    var replacement = new PharmTreeSynthonReactionHelper(lib.getGenericReactants());
    lib.setReactionHelper(replacement);
    assertSame(replacement, lib.getReactionHelper());
    assertEquals(2, replacement.getSynthonsToGenericProductMap().size());
    var carbon = lib.getSynthons().get(0).get(0);
    var oxygen = lib.getSynthons().get(1).get(0);
    int u = carbon.getConnectorLabels().get("U");
    var link = new PharmacophoreNode(List.of(u), new int[] {1, 0, 0, 0, 0, 0},
        List.of(0.0), List.of(0.0), PharmacophoreNode.LINK_NODE);
    carbon.setPharmacophoreTree(pair(link, feature(1 - u, 0, 0, 0, 0, 0, 1)));
    var query = pair(feature(0, 0, 0, 0, 0, 0, 1), feature(1, 1, 1, 0, 0, 0, 0));
    var parent = new FragmentPTreeSearch(mol("CO"), query, lib, 0.1);
    var task = new FragmentMatchSearch(parent, query, carbon, 0, 1, 0, 1, 0, 0,
        PharmacophoreTree.CUT_LEFT, List.of(), List.of(), List.of(), List.of());
    for (int i = 0; i < 2; i++) {
      var r = task.matchSearch();
      assertEquals(0, r.getFragmentSynthonID());
      assertEquals(1, r.getFragmentLinkerID());
      assertSame(carbon, r.getFragmentPTree());
      assertEquals(1, r.getTreeMatching().getSim(), 1e-12);
      var matches = r.getTreeMatching().getMatches();
      assertEquals(1, matches.size());
      assertArrayEquals(new int[] {0}, matches.get(0).getMatch()[0]);
      assertArrayEquals(new int[] {1}, matches.get(0).getMatch()[1]);
      assertTrue(r.getFurtherMatches().isEmpty());
    }
    var first = new FragmentMatching(carbon, 0, 1);
    first.setTreeMatching(new TreeMatcher.TreeMatching());
    var next = new FragmentMatching(oxygen, 1, 1);
    next.setTreeMatching(new TreeMatcher.TreeMatching());
    first.addFurtherMatch(1, next);
    assertEquals(List.of(next), first.getFurtherMatches().get(1));
  }

  @Test
  void weightedFeatureScore() {
    // Two equally sized pairs. One matches exactly, the other has feature Dice 2/3.
    double expected = (1 + (0.3 + 0.7 * 2 / 3)) / 2;
    var hits = unitSearch(0.85);
    assertEquals(Set.of(code("CO")), products(hits));
    for (double score : hits.values()) assertEquals(expected, score, 1e-12);
    assertTrue(unitSearch(0.96).isEmpty());
  }

  @Test
  void cutoff() {
    var hits = unitSearch(0.90);
    assertEquals(!PIN, hits.isEmpty());
    for (double score : hits.values()) assertTrue(score < 0.90);
    var nativeHits = search("CCO", library("C[U]", "[U]CN"), 0.94).search();
    assertEquals(!PIN, nativeHits.isEmpty());
    for (double score : nativeHits.values()) assertTrue(score < 0.94);
  }

  @Test
  void linkTypes() {
    int index = 0;
    for (String symbol : List.of("U", "Np", "Pu", "Am")) {
      index++;
      String mark = "[" + symbol + "]";
      var lib = library("CC" + mark, mark + "OC");
      var helper = lib.getReactionHelper();
      assertEquals("join", lib.getReactionID());
      assertEquals(fragmentCode("CO"), helper.getGenericProduct().getIDCode());
      assertEquals(Map.of(0, List.of(index), 1, List.of(index)), helper.getReactantsWithLinkers());
      var orders = new int[4];
      orders[index - 1] = 1;
      assertArrayEquals(orders, helper.getBondOrders());
      assertTrue(helper.getFormedRings().isEmpty());
      for (var group : lib.getSynthons()) {
        var block = group.get(0);
        assertEquals(index, block.getLinkerNoFromConnectorLabel(symbol));
        var copy = block.getStructure();
        assertEquals(symbol, copy.getAtomLabel(block.getConnectorLabels().get(symbol)));
        copy.clear();
        assertEquals(3, block.getStructure().getAllAtoms());
        var tree = block.getPharmTree();
        assertEquals(1, tree.getLinkNodes());
        assertEquals(2, tree.getSize(), 1e-12);
        var ids = Set.of(0, 1, 2);
        assertEquals(2, FragmentMatchSearch.getSizeOfNodeSet(ids, tree), 1e-12);
        var counts = FragmentMatchSearch.getFunctionalitiesOfNodeSet(ids, tree);
        assertEquals(index + (group == lib.getSynthons().get(1) ? 1 : 0), counts[0]);
      }
      assertEquals(Set.of(code("CCOC")), products(search("CCOC", lib, 0.5).search()));
    }
  }

  @Test
  void minimalPaths() {
    var s = new PharmTreeSynthon(mol("CC(C)O[U]"));
    assertEquals(fragmentCode("O[U]"), s.createMinimalSynthon().getIDCode());
    var t = new PharmTreeSynthon(mol("[U]CC(C)C[Np]"));
    assertEquals(fragmentCode("[U]CCC[Np]"), t.createMinimalSynthon().getIDCode());
    var labels = t.getConnectorLabels();
    var copy = t.getStructure();
    assertEquals(fragmentCode("[U]CCC[Np]"),
        t.cutConnectorPaths(copy, List.of(labels.get("Np"), labels.get("U"))).getIDCode());
    assertEquals(code("[U]CC(C)C[Np]"), copy.getIDCode());
    var y = new PharmTreeSynthon(mol("[U]C(C[Np])(C[Pu])C"));
    assertEquals(fragmentCode("[U]C(C[Np])C[Pu]"), y.createMinimalSynthon().getIDCode());
  }

  @Test
  void longPaths() {
    for (int bonds : new int[] {49, 50, 51, 64}) {
      String input = "[U]" + "C".repeat(bonds - 1) + "[Np]";
      var s = new PharmTreeSynthon(mol(input));
      if (PIN && bonds == 50) {
        assertThrows(ArrayIndexOutOfBoundsException.class, s::createMinimalSynthon);
      } else {
        var path = s.createMinimalSynthon();
        assertEquals(PIN && bonds > 50 ? 2 : bonds + 1, path.getAllAtoms());
        if (!PIN || bonds < 50) assertEquals(code(input), path.getIDCode());
      }
    }
  }

  private static StereoMolecule end(int z, int order) {
    var m = new StereoMolecule();
    m.addAtom(z);
    m.addAtom(92);
    m.addBond(0, 1, order);
    return m;
  }

  @Test
  void preparedEnds() {
    for (int level : new int[] {Molecule.cHelperNeighbours, Molecule.cHelperRings, Molecule.cHelperCIP})
      for (int order = 1; order <= 2; order++) {
        var a = end(6, order);
        var b = end(8, order);
        a.ensureHelperArrays(level);
        b.ensureHelperArrays(level);
        var helper = new PharmTreeSynthonReactionHelper(List.of(a, b));
        assertEquals(code(order == 1 ? "CO" : "C=O"), helper.getGenericProduct().getIDCode());
        assertEquals(order, helper.getBondOrders()[0]);
        assertEquals(0, helper.mapSynthonToGenericProductIndex(0, 0));
        assertEquals(1, helper.mapSynthonToGenericProductIndex(1, 0));
      }
  }

  @Test
  void coldInput() {
    var h = new PharmTreeSynthonReactionHelper(List.of(end(6, 2), end(8, 2)));
    assertEquals(PIN ? 0 : 2, h.getBondOrders()[0]);
    assertEquals(1, h.getGenericProduct().getAllBonds());
    assertEquals(PIN ? 0 : 2, h.getGenericProduct().getBondOrder(0));
    if (!PIN) assertEquals(code("C=O"), h.getGenericProduct().getIDCode());
    assertEquals(PIN ? List.of() : List.of(1), h.getReactantsWithLinkers().get(0));
  }

  private static StereoMolecule withH(String smiles) {
    var m = mol(smiles);
    int c = 0;
    while (m.getAtomicNo(c) != 6) c++;
    m.addBond(c, m.addAtom(1), Molecule.cBondTypeSingle);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  @Test
  void hydrogenMap() {
    for (int level : new int[] {Molecule.cHelperNeighbours, Molecule.cHelperRings, Molecule.cHelperCIP}) {
      var a = withH("C[U]");
      var b = mol("[U]CO");
      a.ensureHelperArrays(level);
      b.ensureHelperArrays(level);
      var helper = new PharmTreeSynthonReactionHelper(List.of(a, b));
      var product = helper.getGenericProduct();
      assertEquals(code("CCO"), product.getIDCode());
      var mapped = new HashSet<Integer>();
      for (int i = 0; i < 2; i++) {
        var part = helper.getSynthons().get(i);
        for (int j = 0; j < part.getAllAtoms(); j++) {
          int z = part.getAtomicNo(j);
          if (z == 92) continue;
          int p = helper.mapSynthonToGenericProductIndex(i, j);
          assertTrue(mapped.add(p));
          assertEquals(PIN && z == 1 ? 8 : PIN && z == 8 ? 1 : z, product.getAtomicNo(p));
        }
      }
      assertEquals(4, mapped.size());
    }
  }

  @Test
  void closureControl() {
    var h = new PharmTreeSynthonReactionHelper(List.of(mol("[U]CC[Np]"), mol("[U]CO[Np]")));
    assertEquals(code("C1COC1"), h.getGenericProduct().getIDCode());
    assertEquals(List.of(Set.of(0, 1, 2, 3)), h.getFormedRings());
    assertEquals(Map.of(0, Set.of(1, 2)), h.getRingWithLinks());
    assertEquals(Map.of(0, Set.of(0, 1)), h.getRingReactantIndeces());
    var old = new PharmTreeSynthonReactionHelper(List.of(mol("[U]C1CC1"), mol("[U]O")));
    assertTrue(old.getFormedRings().isEmpty());
    assertTrue(old.getRingWithLinks().isEmpty());
  }

  @Test
  void mixedRings() {
    var h = new PharmTreeSynthonReactionHelper(List.of(mol("[U]C(C1CC1)C[Np]"), mol("[U]CO[Np]")));
    assertEquals(2, h.getGenericProduct().getRingSet().getSize());
    assertEquals(PIN ? 2 : 1, h.getFormedRings().size());
    if (!PIN) {
      assertEquals(4, h.getFormedRings().get(0).size());
      assertEquals(Map.of(0, Set.of(1, 2)), h.getRingWithLinks());
      assertEquals(Map.of(0, Set.of(0, 1)), h.getRingReactantIndeces());
    }
    var explicit = new PharmTreeSynthonReactionHelper(List.of(withH("[U]CC[Np]"), withH("[U]CO[Np]")));
    assertEquals(PIN ? Map.of() : Map.of(0, Set.of(1, 2)), explicit.getRingWithLinks());
  }

  @Test
  void trimmedClosure() {
    // Both cut paths omit a branch, producing fragment queries even before the fix.
    var lib = library("[U]C(C)C[Np]", "[U]C(C)O[Np]");
    var a = lib.getSynthons().get(0).get(0).getPharmTree();
    var b = lib.getSynthons().get(1).get(0).getPharmTree();
    assertEquals(6, a.getSize() + b.getSize(), 1e-12);
    String expected = "CC1OCC1C";
    assertEquals(Set.of(code(expected)), products(search(expected, lib, 0.7).search()));
  }

  @Test
  void ringGeneration() {
    var lib = library("[U]CC[Np]", "[U]CO[Np]");
    var a = lib.getSynthons().get(0).get(0).getPharmTree();
    var b = lib.getSynthons().get(1).get(0).getPharmTree();
    if (PIN) {
      assertNull(a);
      assertNull(b);
    } else {
      assertEquals(1, a.getLinkNodes());
      assertEquals(1, b.getLinkNodes());
      assertEquals(4, a.getSize() + b.getSize(), 1e-12);
      // The size-zero second subtree is pruned at a cutoff of 0.4.
      assertTrue(search("CC1CCC1", lib, 0.4).search().isEmpty());
      assertEquals(Set.of(code("C1COC1")), products(search("CC1CCC1", lib, 0.1).search()));
      var branched = library("[U]CC[Np]", "[U]C(C)O[Np]");
      assertEquals(Set.of(code("CC1OCC1")), products(search("CC1OCC1", branched, 0.7).search()));
    }
  }
}
