import static com.actelion.research.chem.reaction.Reactor.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class ReactorTest {
  private static final boolean PIN = true;
  private static final int MAP = MODE_FULLY_MAP_REACTIONS, UNIQUE = MODE_REMOVE_DUPLICATE_PRODUCTS;
  private static final String EDIT = "[CH3:1][OH:2]>>[CH2:1]=[O:2]";
  private static final String JOIN = "[CH3:1]Br.[OH2:2]>>[CH3:1][OH:2]";
  private static final String HAL = "[CH3:1]Br>>[CH3:1]N";

  private static Reaction generic(String text) throws Exception {
    return new SmilesParser(SmilesParser.MODE_SINGLE_DOT_SEPARATOR).parseReaction(text);
  }

  private static StereoMolecule mol(String text) {
    var m = new SmilesParser().parseMolecule(text);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static String id(String text) {
    return mol(text).getIDCode();
  }

  private static StereoMolecule single(Reactor r) {
    var p = r.getProducts();
    assertEquals(1, p.length);
    assertEquals(1, p[0].length);
    assertEquals(p[0][0].getIDCode(), r.getProductIDCodes()[0][0]);
    return p[0][0];
  }

  private static List<String> products(Reactor r) {
    var actual = r.getProductIDCodes();
    var p = r.getProducts();
    assertEquals(p.length, actual.length);
    List<String> ids = new ArrayList<>();
    for (int i = 0; i < p.length; i++) {
      assertEquals(1, p[i].length);
      assertEquals(1, actual[i].length);
      assertEquals(p[i][0].getIDCode(), actual[i][0]);
      ids.add(actual[i][0]);
    }
    Collections.sort(ids);
    return ids;
  }

  private static List<String> ids(String... smiles) {
    return Arrays.stream(smiles).map(ReactorTest::id).sorted().toList();
  }

  private static Map<Integer, Integer> mapped(Reaction r, boolean reactant) {
    Map<Integer, Integer> labels = new TreeMap<>();
    for (int i = 0; i < (reactant ? r.getReactants() : r.getProducts()); i++) {
      var m = reactant ? r.getReactant(i) : r.getProduct(i);
      m.ensureHelperArrays(Molecule.cHelperNeighbours);
      for (int a = 0; a < m.getAtoms(); a++) {
        int k = m.getAtomMapNo(a);
        if (k != 0) assertNull(labels.put(k, m.getAtomicNo(a)));
      }
    }
    return labels;
  }

  @Test
  void emptyMapping() throws Exception {
    for (int mode : new int[] {MAP, MAP | UNIQUE}) {
      var r = new Reactor(generic(EDIT), mode, 4);
      for (String x : List.of("CC", "CC(C)(O)C")) {
        assertEquals(x.contains("O"), r.setReactant(0, mol(x)));
        assertTrue(products(r).isEmpty());
        if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, r::getFullyMappedReactions);
        else assertEquals(0, r.getFullyMappedReactions().length);
        assertTrue(r.setReactant(0, mol("CCO")));
        assertEquals(1, r.getFullyMappedReactions().length);
      }
      var pair = new Reactor(generic(JOIN), mode, 4);
      assertTrue(pair.setReactant(0, mol("CCBr")));
      if (PIN) {
        assertThrows(NullPointerException.class, pair::getFullyMappedReactions);
        assertThrows(NullPointerException.class, pair::getProducts);
        assertThrows(NullPointerException.class, pair::getProductIDCodes);
      } else {
        assertEquals(0, pair.getFullyMappedReactions().length);
        assertTrue(products(pair).isEmpty());
      }
      assertTrue(pair.setReactant(1, mol("CO")));
      assertEquals(id("CCOC"), single(pair).getIDCode());
    }
  }

  @Test
  void reuse() throws Exception {
    var r = new Reactor(generic(EDIT));
    assertTrue(products(r).isEmpty());
    assertTrue(r.setReactant(0, mol("CCO")));
    var first = single(r);
    assertFalse(r.setReactant(0, mol("CC")));
    assertTrue(products(r).isEmpty());
    // A matching site may be discarded by the subsequent free valence check.
    assertTrue(r.setReactant(0, mol("CC(O)(C)C")));
    assertTrue(products(r).isEmpty());
    assertTrue(r.setReactant(0, mol("CC(O)C")));
    assertEquals(id("CC(=O)C"), single(r).getIDCode());
    assertEquals(id("CC=O"), first.getIDCode());
  }

  @Test
  void incomingMap() throws Exception {
    for (int mode : new int[] {0, UNIQUE, MODE_RETAIN_COORDINATES})
      for (boolean automatic : new boolean[] {false, true})
        for (int k : new int[] {1, 2}) {
          var m = mol("CCC(O)C");
          m.setAtomMapNo(0, k, automatic);
          var r = new Reactor(generic(EDIT), mode, 4);
          assertTrue(r.setReactant(0, m));
          var p = single(r);
          assertEquals(id(PIN ? (k == 1 ? "CCCC=O" : "CC1=CC1") : "CCC(=O)C"), p.getIDCode());
          assertEquals(k, m.getAtomMapNo(0));
          assertEquals(automatic, m.isAutoMappedAtom(0));
          for (int i = 0; i < p.getAllAtoms(); i++) assertEquals(0, p.getAtomMapNo(i));
        }
  }

  @Test
  void labelControls() throws Exception {
    for (String x : List.of("CCC(O)C", "[CH3:9]CC(O)C", "CCC(O)[CH3:1]", "CC(O)CC")) {
      var r = new Reactor(generic(EDIT));
      assertTrue(r.setReactant(0, mol(x)));
      assertEquals(id("CCC(=O)C"), single(r).getIDCode());
    }
    for (int i = 1; i <= 2; i++) {
      var r = new Reactor(generic(EDIT), MAP, 2);
      var m = mol("CCC(O)C");
      m.setAtomMapNo(0, i, false);
      assertTrue(r.setReactant(0, m));
      assertEquals(id("CCC(=O)C"), single(r).getIDCode());
      var t = r.getFullyMappedReactions()[0];
      assertEquals(mapped(t, true), mapped(t, false));
      assertEquals(5, mapped(t, false).size());
      assertEquals(i, m.getAtomMapNo(0));
    }
  }

  private static StereoMolecule substitute(String x, long hint) throws Exception {
    var g = generic(HAL);
    if (hint != 0) g.getProduct(0).setAtomQueryFeature(0, hint, true);
    var r = new Reactor(g);
    assertTrue(r.setReactant(0, mol(x)));
    var p = single(r);
    p.ensureHelperArrays(Molecule.cHelperCIP);
    return p;
  }

  @Test
  void shiftedRacemate() throws Exception {
    for (String prefix : List.of("[Cl-].", "[Na+].[Cl-].")) {
      var p = substitute(prefix + "C[C@H](Br)[C@H](F)O", Molecule.cAtomQFRxnParityRacemize);
      assertEquals(6, p.getAtoms());
      assertTrue(p.isAtomStereoCenter(1));
      assertTrue(p.isAtomStereoCenter(2));
      assertEquals(Molecule.cBondTypeSingle, p.getBondOrder(p.getBond(1, 5)));
      assertEquals(7, p.getAtomicNo(5));
      assertEquals(PIN ? Molecule.cESRTypeAbs : Molecule.cESRTypeAnd, p.getAtomESRType(1));
      assertEquals(
          PIN && prefix.equals("[Cl-].") ? Molecule.cESRTypeAnd : Molecule.cESRTypeAbs,
          p.getAtomESRType(2));
    }
  }

  @Test
  void racemateControl() throws Exception {
    for (String suffix : List.of("", ".[Cl-]")) {
      var p = substitute("C[C@H](Br)[C@H](F)O" + suffix, Molecule.cAtomQFRxnParityRacemize);
      assertEquals(Molecule.cESRTypeAnd, p.getAtomESRType(1));
      assertEquals(Molecule.cESRTypeAbs, p.getAtomESRType(2));
      assertEquals(0, p.getAtomESRGroup(1));
    }
    assertEquals(Molecule.cAtomParityUnknown, substitute("C[C@H](Br)O", 0).getAtomParity(1));
  }

  @Test
  void stereoHints() throws Exception {
    for (String skeleton :
        List.of("C[C@H](Br)O", "Br[C@H](O)C", "O[C@H](Br)C", "F[C@](Cl)(Br)I", "Br[C@](Cl)(F)I")) {
      for (boolean mirror : new boolean[] {false, true}) {
        String x = mirror ? skeleton.replace("@", "@@") : skeleton;
        String kept = x.replace("Br", "N");
        String inverted = mirror ? kept.replace("@@", "@") : kept.replace("@", "@@");
        assertNotEquals(id(kept), id(inverted));
        assertEquals(id(kept), substitute(x, Molecule.cAtomQFRxnParityRetain).getIDCode());
        assertEquals(id(inverted), substitute(x, Molecule.cAtomQFRxnParityInvert).getIDCode());
      }
    }
  }

  @Test
  void emptyLimit() throws Exception {
    for (int mode : new int[] {0, UNIQUE, MAP, MAP | UNIQUE}) {
      var r = new Reactor(generic(EDIT), mode, 0);
      assertTrue(r.setReactant(0, mol("OCCO")));
      if (PIN) {
        assertArrayEquals(new StereoMolecule[2][], r.getProducts());
        assertArrayEquals(new String[2][], r.getProductIDCodes());
        if ((mode & MAP) != 0) {
          var t = r.getFullyMappedReactions();
          assertEquals(2, t.length);
          assertNotNull(t[0]);
          assertNull(t[1]);
        }
      } else {
        assertTrue(products(r).isEmpty());
        if ((mode & MAP) != 0) assertEquals(0, r.getFullyMappedReactions().length);
      }
    }
    if (PIN) {
      var r = new Reactor(generic(EDIT), 0, -1);
      assertTrue(r.setReactant(0, mol("CO")));
      assertArrayEquals(new String[1][], r.getProductIDCodes());
    } else assertThrows(IllegalArgumentException.class, () -> new Reactor(generic(EDIT), 0, -1));
  }

  @Test
  void positiveLimits() throws Exception {
    for (int limit = 1; limit <= 5; limit++)
      for (boolean unique : new boolean[] {false, true}) {
        var r = new Reactor(generic(EDIT), MAP | (unique ? UNIQUE : 0), limit);
        assertTrue(r.setReactant(0, mol("OCC(O)CO")));
        var codes = products(r);
        assertEquals(Math.min(limit, unique ? 2 : 3), codes.size());
        var t = r.getFullyMappedReactions();
        assertEquals(codes.size(), t.length);
        for (int j = 0; j < t.length; j++) {
          assertEquals(r.getProductIDCodes()[j][0], t[j].getProduct(0).getIDCode());
          assertEquals(mapped(t[j], true), mapped(t[j], false));
        }
        if (limit >= 3)
          assertEquals(
              unique ? ids("OCC(O)C=O", "OCC(=O)CO") : ids("OCC(O)C=O", "OCC(O)C=O", "OCC(=O)CO"),
              codes);
      }
  }

  @Test
  void booleanConstructor() throws Exception {
    for (boolean keep : new boolean[] {false, true}) {
      var r = new Reactor(generic(EDIT), keep);
      assertTrue(r.setReactant(0, mol("OCCO")));
      var p = single(r);
      assertEquals(id("OCC=O"), p.getIDCode());
      for (int i = 0; i < p.getAllAtoms(); i++) assertEquals(0, p.getAtomMapNo(i));
    }
  }

  @Test
  @SuppressWarnings("deprecation")
  void constructorFlags() throws Exception {
    var g = generic(EDIT);
    var r = new Reactor(g, true, true, 9, true);
    assertTrue(g.getReactant(0).isFragment());
    assertFalse(g.getProduct(0).isFragment());
    assertTrue(r.setReactant(0, mol("OCCO")));
    var t = r.getFullyMappedReactions();
    assertEquals(1, t.length);
    assertEquals(4, mapped(t[0], true).size());
    assertEquals(mapped(t[0], true), mapped(t[0], false));
    assertEquals(id("OCC=O"), single(r).getIDCode());
  }

  @Test
  void detachedMaps() throws Exception {
    for (String x : List.of("CCOC", "COCC")) {
      var r = new Reactor(generic("[CH3:1]O>>[CH4:1]"), MAP | UNIQUE, 4);
      assertTrue(r.setReactant(0, mol(x)));
      assertEquals(ids("CC", "C"), products(r));
      for (var t : r.getFullyMappedReactions()) {
        var left = mapped(t, true);
        var right = mapped(t, false);
        assertEquals(1, t.getProducts());
        assertEquals(PIN ? 3 : right.size(), left.size());
        assertTrue(left.entrySet().containsAll(right.entrySet()));
        assertEquals(!PIN, t.isMapped());
      }
    }
    var r = new Reactor(generic(EDIT), MAP, 1);
    var x = mol("[Na+].CCO");
    assertTrue(r.setReactant(0, x));
    var t = r.getFullyMappedReactions()[0];
    assertEquals(PIN ? 4 : 3, mapped(t, true).size());
    assertEquals(3, mapped(t, false).size());
    assertEquals(!PIN, t.isMapped());
    assertEquals(0, x.getAtomMapNo(0));
  }

  @Test
  void splitProducts() throws Exception {
    var r = new Reactor(generic("[CH3:8][OH:2]>>[CH4:8].[OH2:2]"), MAP, 1);
    assertTrue(r.setReactant(0, mol("CCO")));
    assertArrayEquals(new String[] {id("CC"), id("O")}, r.getProductIDCodes()[0]);
    var t = r.getFullyMappedReactions()[0];
    assertEquals(2, t.getProducts());
    assertEquals(mapped(t, true), mapped(t, false));
    assertEquals(Map.of(8, 6, 2, 8, 9, 6), mapped(t, false));
    assertTrue(t.isMapped());
  }

  @Test
  void multipleMatches() throws Exception {
    var r = new Reactor(generic(JOIN), MAP | UNIQUE, 10);
    assertTrue(r.setReactant(1, mol("CCC(O)CO")));
    assertTrue(r.setReactant(0, mol("CC(Br)CCBr")));
    assertEquals(
        ids("CCC(CO)OC(C)CCBr", "CCC(CO)OCCC(C)Br", "CCC(COC(C)CCBr)O", "CCC(COCCC(C)Br)O"),
        products(r));
    for (var t : r.getFullyMappedReactions()) {
      assertEquals(2, t.getReactants());
      assertEquals(1, t.getProducts());
      assertEquals(mapped(t, true), mapped(t, false));
      assertEquals(11, mapped(t, true).size());
      assertTrue(t.isMapped());
    }
    assertTrue(r.setReactant(1, mol("CO")));
    assertEquals(ids("COC(C)CCBr", "COCCC(C)Br"), products(r));
  }

  @Test
  void chargeCorrection() throws Exception {
    for (int mode : new int[] {0, MODE_ALLOW_CHARGE_CORRECTIONS}) {
      var r = new Reactor(generic(JOIN), mode, 4);
      assertTrue(r.setReactant(0, mol("CCBr")));
      var acetate = mol("CC(=O)[O-]");
      r.setReactant(1, acetate);
      if (mode == 0) assertTrue(products(r).isEmpty());
      else assertEquals(id("CC(=O)OCC"), single(r).getIDCode());
      assertEquals(-1, acetate.getAtomCharge(3));
      assertTrue(r.setReactant(1, mol("CC(=O)O")));
      assertEquals(id("CC(=O)OCC"), single(r).getIDCode());
    }
  }

  @Test
  void bondOrderChange() throws Exception {
    int lower = Molecule.cBondTypeSingle | Molecule.cBondTypeDouble;
    int upper = Molecule.cBondTypeDouble | Molecule.cBondTypeTriple;
    String[] pairs = {"CC", "C=C", "C#C"};
    for (int from : new int[] {lower, upper})
      for (int to : new int[] {lower, upper}) {
        var g = generic("[CH3:1][CH3:2]>>[CH3:1][CH3:2]");
        g.getReactant(0).setBondQueryFeature(0, from, true);
        g.getProduct(0).setBondQueryFeature(0, to, true);
        var r = new Reactor(g);
        for (int i = 0; i < 3; i++) {
          boolean allowed = (from & (1 << i)) != 0;
          assertEquals(allowed, r.setReactant(0, mol(pairs[i])));
          if (allowed) {
            int shift = from == to ? 0 : from == lower ? 1 : -1;
            var p = single(r);
            assertEquals(1 + i + shift, p.getBondOrder(0));
            assertEquals(0, p.getBondQueryFeatures(0));
            assertFalse(p.isFragment());
          } else assertTrue(products(r).isEmpty());
        }
      }
  }

  @Test
  void isotopeAndRemoteStereo() throws Exception {
    for (String x : List.of("[13CH3]CC(O)C", "C[C@H](F)CO", "C[C@@H](F)CO")) {
      var r = new Reactor(generic(EDIT));
      assertTrue(r.setReactant(0, mol(x)));
      String expected = x.startsWith("[13") ? "[13CH3]CC(=O)C" : x.replace("CO", "C=O");
      assertEquals(id(expected), single(r).getIDCode());
    }
  }
}
