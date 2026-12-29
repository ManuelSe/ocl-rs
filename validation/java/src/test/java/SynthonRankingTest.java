import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.chemicalspaces.ptree.search.*;
import com.actelion.research.chem.chemicalspaces.ptree.search.FragmentPTreeSearch.*;
import com.actelion.research.chem.chemicalspaces.ptree.synthon.*;
import com.actelion.research.chem.descriptor.pharmacophoretree.*;
import com.actelion.research.chem.descriptor.pharmacophoretree.TreeMatcher.*;
import com.actelion.research.chem.hyperspace.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class SynthonRankingTest {

  private static StereoMolecule mol(String smiles) {
    var m = new SmilesParser().parseMolecule(smiles);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static String code(String smiles) {
    return mol(smiles).getIDCode();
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

  private static PharmacophoreNode feature(int atom, int... features) {
    return new PharmacophoreNode(List.of(atom), features, List.of(1.0), List.of(1.0), 0);
  }

  @Test
  void roleSpecificTree() {
    var lib = library("C[U]", "O[U]");
    var helper = lib.getReactionHelper();
    var generator = new SynthonPharmTreeGenerator(lib);
    for (int role = 0; role < 2; role++) {
      var block = lib.getSynthons().get(role).get(0);
      var bb = block.getStructure();
      int connector = bb.getAtomicNo(0) == 92 ? 0 : 1;
      var tree =
          generator.calculatePTree(
              bb,
              helper.getGenericProduct(),
              role,
              helper.getRingReactantIndeces(),
              helper.getReactantsWithLinkers());
      assertEquals(2, tree.getNodes().size());
      assertEquals(1, tree.getEdges().size());
      for (var n : tree.getNodes()) {
        if (n.isLinkNode()) {
          assertEquals(List.of(connector), n.getAtoms());
          assertEquals(1, n.getFunctionalities()[0]);
        } else {
          assertEquals(List.of(1 - connector), n.getAtoms());
          assertEquals(1, n.getSize());
          if (role == 1) assertArrayEquals(new int[] {1, 1, 0, 0, 0, 0}, n.getFunctionalities());
        }
      }
      assertEquals(1, tree.getNodes().stream().filter(PharmacophoreNode::isLinkNode).count());
      assertEquals(code(role == 0 ? "C[U]" : "O[U]"), block.getStructure().getIDCode());
    }
  }

  @Test
  void synthonIdentifiers() {
    var lib = library("C[U] C[U]", "O[U]");
    var groups = new SimpleSynthon[2][];
    for (int role = 0; role < 2; role++) {
      var pool = lib.getSynthons().get(role);
      groups[role] = new SimpleSynthon[pool.size()];
      for (int j = 0; j < pool.size(); j++) {
        var b = pool.get(j);
        groups[role][j] =
            new SimpleSynthon(
                b.getStructure().getIDCode(),
                b.getId(),
                lib.getReactionID(),
                Integer.toString(role));
      }
    }
    var hit = new SimpleCombinatorialHit(lib.getReactionID(), groups);
    var q = mol("CO");
    var matches =
        new FragmentPTreeSearch(q, new DescriptorHandlerPTree().createDescriptor(q), lib, 0.1)
            .search();
    assertEquals("join", hit.rxnId);
    assertEquals(2, hit.synthons[0].length);
    var right = hit.synthons[1][0];
    assertEquals("1.0", right.synthonId);
    assertEquals(code("O[U]"), right.idcode);
    for (int j = 0; j < 2; j++) {
      var left = hit.synthons[0][j];
      assertEquals("0." + j, left.synthonId);
      assertEquals(code("C[U]"), left.idcode);
      assertEquals(hit.rxnId, left.rxnId);
      assertEquals("0", left.synthonSet);
      assertTrue(
          matches.containsKey(
              String.join("____", code("CO"), left.synthonId, right.synthonId, hit.rxnId)));
    }
  }

  private static FragmentMatching scored(
      PharmTreeSynthon b, int acceptor, int donor, double expected) {
    var pair = new FeatureMatch(new int[][] {{0}, {0}});
    pair.calculate(
        List.of(feature(0, 1, 0, 0, 0, 0, 0)), List.of(feature(0, acceptor, donor, 0, 0, 0, 0)));
    assertEquals(expected, pair.getSim(), 1e-12);
    var tree = new TreeMatching();
    tree.addFeatureMatch(pair);
    tree.calculate();
    assertEquals(expected, tree.getSim(), 1e-12);
    var fm = new FragmentMatching(b, 0, 1);
    fm.setTreeMatching(tree);
    fm.calculate();
    return fm;
  }

  @Test
  void rankingAfterSearch() throws ReflectiveOperationException {
    var lib = library("C[U] N[U]", "[U]CO [U]CN");
    var q = mol("CCO");
    var search =
        new FragmentPTreeSearch(q, new DescriptorHandlerPTree().createDescriptor(q), lib, 0.01);
    var hits = search.search();
    assertTrue(hits.containsKey(code("CCO") + "____0.0____1.0____join"));
    // No public accessor or constructor exposes a SearchResult. Use a populated cell only.
    var field = FragmentPTreeSearch.class.getDeclaredField("edgeLinkTable");
    assertTrue(field.trySetAccessible());
    var table = (SearchResult[][]) field.get(search);
    var cell =
        Arrays.stream(table[0])
            .filter(c -> c != null && !c.getResults().isEmpty())
            .findFirst()
            .orElseThrow();
    var saved = cell.getResults();
    var block = cell.getResult(0).getFragmentPTree();
    assertTrue(lib.getSynthons().get(0).contains(block));
    try {
      // Controlled unit features isolate ranking from atom attribution and library order.
      var low = scored(block, 0, 1, 0.3);
      var high = scored(block, 1, 0, 1);
      var partial = scored(block, 1, 1, 0.3 + 0.7 * 2 / 3);
      var joined = scored(block, 1, 0, 1);
      joined.addFragmentMatch(low);
      joined.getTreeMatching().calculate();
      joined.calculate();
      assertEquals(0.65, joined.getTreeMatching().getSim(), 1e-12);
      assertEquals(1, low.getTreeMatching().getMatches().size());
      var extended = scored(block, 0, 1, 0.3);
      extended.addFurtherMatches(2, List.of(high, low));
      extended.calculate();
      assertEquals(List.of(high, low), extended.getFurtherMatches().get(2));
      cell.setResult(new ArrayList<>());
      cell.addResult(List.of(low, joined, high));
      cell.addResult(partial);
      cell.addResult(extended);
      assertEquals(List.of(high, partial, joined, extended, low), cell.getResults());
      assertSame(partial, cell.getResult(1));
    } finally {
      cell.setResult(saved);
    }
    var replay = new LinkedHashMap<String, Double>();
    search.getHits(replay);
    assertEquals(hits, replay);
  }

  @Test
  void mergeSubtrees() {
    var lib = library("C[U]", "[U]C[Np]", "[Np]O [Np]N");
    var center = lib.getSynthons().get(1).get(0);
    var left = new FragmentMatching(center, 1, 1);
    var right = new FragmentMatching(center, 1, 1);
    var choices = lib.getSynthons().get(2);
    var o = new FragmentMatching(choices.get(0), 2, 2);
    var n = new FragmentMatching(choices.get(1), 2, 2);
    left.addFurtherMatch(2, o);
    right.addFurtherMatches(2, List.of(n));
    left.addFragmentMatch(right);
    assertEquals(List.of(o, n), left.getFurtherMatches().get(2));
    assertEquals(List.of(n), right.getFurtherMatches().get(2));
  }

  @Test
  void isotopeFilter() {
    var query = mol("CO");
    query.setFragment(true);
    var loose = new SubstructureFilter(query);
    var exact =
        new SubstructureFilter(query, SSSearcher.cDefaultMatchMode | SSSearcher.cMatchAtomMass);
    for (var s : List.of("CCO", "C[13CH2]O", "CCN", "OCC")) {
      var target = mol(s);
      String before = target.getIDCode();
      assertEquals(!s.equals("CCN"), loose.moleculeQualifies(target));
      assertEquals(s.equals("CCO") || s.equals("OCC"), exact.moleculeQualifies(target));
      assertEquals(before, target.getIDCode());
    }
  }
}
