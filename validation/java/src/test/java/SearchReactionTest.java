import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.SSSearcher.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.SSSearcher;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.reaction.Reaction;
import com.actelion.research.chem.reaction.ReactionEncoder;
import com.actelion.research.chem.reaction.Transformer;
import com.google.gson.Gson;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;

class SearchReactionTest {
  record Query(String id, String query, String target, int[] counts, List<String> pairs) {}
  record Edit(String id, String reactant, String product, int[] atomicNumbers, int[] center,
              int[] implicitHydrogens) {}
  record Cases(String pin, String protocol, List<Query> queries, Edit oxidation) {}

  private static Cases cases() throws Exception {
    var c = new Gson().fromJson(Files.readString(Path.of("../search/cases.json")), Cases.class);
    assertEquals("8b796f0e9e24d0e216baf42419806ed62f863ccf", c.pin);
    assertEquals("search-v1", c.protocol);
    assertEquals(List.of("path","star","cycle","split","directed","reversed","wrong-order"),
        c.queries.stream().map(Query::id).toList());
    assertEquals("ethanol", c.oxidation.id);
    return c;
  }

  private static StereoMolecule query(String smiles) {
    var q = Runner.parse(smiles);
    q.setFragment(true);
    return q;
  }

  @Test
  void countModesAndEmbeddings() throws Exception {
    int[] modes = {cCountModeExistence, cCountModeFirstMatch, cCountModeSeparated,
        cCountModeOverlapping, cCountModeRigorous, cCountModeUnique};
    var s = new SSSearcher();
    for (var c : cases().queries) {
      s.setMol(query(c.query), Runner.parse(c.target));
      assertEquals(modes.length, c.counts.length);
      for (int i = 0; i < modes.length; i++) {
        assertEquals(c.counts[i], s.findFragmentInMolecule(modes[i], cDefaultMatchMode),
            c.id + " mode " + modes[i]);
        if (modes[i] == cCountModeExistence) continue;
        assertEquals(c.counts[i], s.getMatchList().size());
        Set<String> found = new HashSet<>();
        for (int[] hit : s.getMatchList()) {
          assertEquals(2, hit.length);
          String pair = "" + hit[0] + hit[1];
          assertTrue(c.pairs.contains(pair), c.id);
          assertTrue(found.add(pair));
        }
        if (modes[i] == cCountModeRigorous) assertEquals(Set.copyOf(c.pairs), found);
      }
      assertEquals(c.counts[3], s.findFragmentInMolecule());
      assertEquals(!c.pairs.isEmpty(), s.isFragmentInMolecule());
    }
  }

  private static void hits(StereoMolecule q, StereoMolecule target, Integer... expected) {
    var s = new SSSearcher();
    s.setMol(q, target);
    assertEquals(expected.length, s.findFragmentInMolecule());
    assertEquals(Set.of(expected),
        new HashSet<>(s.getMatchList().stream().map(a -> a[0]).toList()));
  }

  @Test
  void wildcardAtomListsAndNegativeEnvironment() {
    var target = Runner.parse("NCCO");
    var q = query("C");
    q.setAtomQueryFeature(0, cAtomQFAny, true);
    hits(q, target, 0, 1, 2, 3);
    q = query("C");
    q.setAtomList(0, new int[] {7, 8}, false);
    hits(q, target, 0, 3);
    q = query("C");
    q.setAtomList(0, new int[] {7, 8}, true);
    hits(q, target, 1, 2);
    q = query("CO");
    q.setAtomQueryFeature(1, cAtomQFExcludeGroup, true);
    hits(q, target, 1);
    hits(q, Runner.parse("OCCN"), 2);
  }

  @Test
  void maskedAtomsAndIsotopeModes() {
    var s = new SSSearcher();
    s.setMol(query("CC"), Runner.parse("CCC"));
    boolean[] mask = {false, true, false};
    assertEquals(0, s.findFragmentInMolecule(cCountModeRigorous, cDefaultMatchMode, mask));
    assertArrayEquals(new boolean[]{false,true,false}, mask);
    assertEquals(4, s.findFragmentInMolecule(cCountModeRigorous, cDefaultMatchMode));
    s.setMol(query("C"), Runner.parse("[13CH4]"));
    assertTrue(s.isFragmentInMolecule());
    s.setMol(query("C"), Runner.parse("[13CH4]"));
    assertFalse(s.isFragmentInMolecule(cDefaultMatchMode | cMatchAtomMass));
    s.setFragment(query("[13CH4]"));
    assertTrue(s.isFragmentInMolecule(cDefaultMatchMode | cMatchAtomMass));
  }

  private static StereoMolecule mapped(String smiles) {
    var m = Runner.parse(smiles);
    for (int a=0; a<m.getAllAtoms(); a++) m.setAtomMapNo(a, a+1, false);
    return m;
  }

  private static Reaction reaction(Edit e) {
    var r = new Reaction();
    r.addReactant(mapped(e.reactant));
    r.addProduct(mapped(e.product));
    return r;
  }

  private static void verifyEdit(Edit e, StereoMolecule m, int side) {
    m.ensureHelperArrays(cHelperNeighbours);
    assertEquals(e.atomicNumbers.length, m.getAllAtoms());
    assertEquals(2, m.getAllBonds());
    int[] byMap = {-1,-1,-1,-1};
    for (int a=0; a<m.getAllAtoms(); a++) {
      int n = m.getAtomMapNo(a);
      assertTrue(n >= 1 && n <= 3);
      assertEquals(-1, byMap[n]);
      byMap[n] = a;
      assertEquals(e.atomicNumbers[n-1], m.getAtomicNo(a));
      assertEquals(0, m.getAtomCharge(a));
    }
    assertEquals(1, m.getBondOrder(m.getBond(byMap[1], byMap[2])));
    assertEquals(side+1, m.getBondOrder(m.getBond(byMap[2], byMap[3])));
    assertEquals(e.implicitHydrogens[side], m.getImplicitHydrogens());
  }

  @Test
  void mappedRoundTripAndLostMappingControl() throws Exception {
    var e = cases().oxidation;
    var r = reaction(e);
    var code = ReactionEncoder.encode(r, false, ReactionEncoder.INCLUDE_MAPPING);
    for (var rxn : List.of(r, ReactionEncoder.decode(code, false))) {
      assertTrue(rxn.isMapped());
      assertEquals(1, rxn.getReactants());
      assertEquals(1, rxn.getProducts());
      verifyEdit(e, rxn.getReactant(0), 0);
      verifyEdit(e, rxn.getProduct(0), 1);
      var flags = rxn.getReactionCenterMapNos();
      assertArrayEquals(e.center, java.util.stream.IntStream.range(0, flags.length)
          .filter(n -> flags[n]).toArray());
    }
    var bare = ReactionEncoder.decode(ReactionEncoder.encode(r, false,
        ReactionEncoder.INCLUDE_RXN_CODE_ONLY), false);
    assertFalse(bare.isMapped());
    assertNull(bare.getReactionCenterMapNos());
  }

  @Test
  void malformedAndSparseMappings() throws Exception {
    var e = cases().oxidation;
    // Zero denotes an unmapped atom even when the same site is missing on both sides.
    for (int missing : new int[] {1, 7}) {
      var incomplete = reaction(e);
      for (int side = 0; side < 2; side++)
        for (int a = 0; a < 3; a++)
          if ((missing & (1 << a)) != 0)
            incomplete.getMolecule(side).setAtomMapNo(a, 0, false);
      assertFalse(incomplete.isPerfectlyMapped());
    }
    var single = new Reaction();
    single.addReactant(Runner.parse("C"));
    single.addProduct(Runner.parse("C"));
    assertFalse(single.isPerfectlyMapped());
    for (int i=0; i<2; i++) {
      var duplicate = reaction(e);
      duplicate.getMolecule(i).setAtomMapNo(1, 1, false);
      assertFalse(duplicate.isPerfectlyMapped());
      var ex = assertThrows(Exception.class, duplicate::validateMapping);
      assertTrue(ex.getMessage().startsWith("Duplicate mapping no"));
    }
    var r = reaction(e);
    for (int i=0; i<2; i++) r.getMolecule(i).setAtomMapNo(2, 7, false);
    r.validateMapping();
    for (int i=0; i<2; i++) verifyEdit(e, r.getMolecule(i), i);
  }

  @Test
  void bondTransformationAndValenceGuard() throws Exception {
    var e = cases().oxidation;
    var reactant = mapped("CO");
    reactant.setFragment(true);
    var t = new Transformer(reactant, mapped("C=O"), "oxidize");
    var target = mapped(e.reactant);
    assertEquals(1, t.setMolecule(target, cCountModeOverlapping));
    verifyEdit(e, target, 0);
    t.applyTransformation(target, 0);
    verifyEdit(e, target, 1);
    assertEquals(0, t.setMolecule(target, cCountModeOverlapping));
    assertEquals(0, t.setMolecule(Runner.parse("CC(C)(C)O"), cCountModeOverlapping));
  }

  @Test
  void cachedSearchMode() {
    // search-001. Fail on unexpected fixes pending scientific review.
    for (boolean strictFirst : new boolean[] {false, true}) {
      var s = new SSSearcher();
      var q = query("C");
      var target = Runner.parse("[13CH4]");
      int strict = cDefaultMatchMode | cMatchAtomMass;
      int second = strictFirst ? cDefaultMatchMode : strict;
      s.setMol(q, target);
      assertEquals(!strictFirst, s.isFragmentInMolecule(strictFirst ? strict : cDefaultMatchMode));
      assertEquals(!strictFirst, s.isFragmentInMolecule(second), "stale features");
      s.setMol(q, target);
      assertEquals(strictFirst, s.isFragmentInMolecule(second), "fresh features");
    }
  }

  @Test
  void rejectedPerfectMapping() throws Exception {
    // reaction-001. Validate the bijection separately from the observed API result.
    var e = cases().oxidation;
    var r = reaction(e);
    r.validateMapping();
    verifyEdit(e, r.getReactant(0), 0);
    verifyEdit(e, r.getProduct(0), 1);
    assertEquals(3, r.getHighestMapNo());
    assertFalse(r.isPerfectlyMapped(), "unexpected fix requires review");
  }
}
