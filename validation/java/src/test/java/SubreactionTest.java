import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.DescriptorHandlerLongFFP512;
import com.actelion.research.chem.reaction.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;

class SubreactionTest {
  private static final boolean PIN = true;
  private static final int DEFAULT = SSSearcher.cDefaultMatchMode;
  private static final String EDIT = "[CH3:1][OH:2]>>[CH2:1]=[O:2]";
  private static final String HIT = "C[CH2:20][OH:7]>>[O:7]=[CH:20]C";
  private static final String BACK = "[O:7]=[CH:20]C>>C[CH2:20][OH:7]";
  private static final String HYDROLYSIS = "[CH3:7][Br:2].[OH-:3]>>[CH3:7][OH:3].[Br-:2]";

  private static Reaction rx(String text) throws Exception {
    return new SmilesParser(SmilesParser.MODE_SINGLE_DOT_SEPARATOR).parseReaction(text);
  }

  private static byte[] bytes(String x) {
    return x == null ? null : x.getBytes(StandardCharsets.UTF_8);
  }

  private static void put(SRSearcher search, Reaction r, boolean query, boolean encoded) {
    if (encoded) {
      String[] a = ReactionEncoder.encode(r, false);
      if (query) search.setQuery(bytes(a[0]), bytes(a[1]), bytes(a[2]), null, null);
      else search.setReaction(bytes(a[0]), bytes(a[1]), bytes(a[2]), null, null);
    } else if (query) search.setQuery(r);
    else search.setReaction(r);
  }

  private static SRSearcher setup(Reaction q, Reaction t, boolean encoded) {
    var s = new SRSearcher();
    put(s, q, true, encoded);
    put(s, t, false, encoded);
    return s;
  }

  private static void check(String q, String t, int mode, boolean hit) throws Exception {
    for (boolean encoded : new boolean[] {false, true}) {
      var s = setup(rx(q), rx(t), encoded);
      assertEquals(hit, s.isQueryInReaction(mode), q + " in " + t + " encoded=" + encoded);
      assertEquals(hit, s.isQueryInReaction(mode));
    }
  }

  @Test
  void oneSidedCode() throws Exception {
    for (String a : List.of("C>>", ">>C"))
      for (boolean query : new boolean[] {true, false}) {
        var x = rx(a);
        var intact = rx("C>>C");
        assertEquals(1, x.getMolecules());
        var q = query ? x : intact;
        var t = query ? intact : x;
        assertFalse(setup(q, t, false).isQueryInReaction());
        var s = setup(q, t, true);
        if (PIN && a.startsWith("C"))
          assertThrows(IndexOutOfBoundsException.class, s::isQueryInReaction);
        else if (PIN && query) assertThrows(NullPointerException.class, s::isQueryInReaction);
        else assertFalse(s.isQueryInReaction());
        put(s, rx("C>>C"), query, true);
        assertTrue(s.isQueryInReaction());
      }
  }

  @Test
  void missingInput() throws Exception {
    var s = new SRSearcher();
    assertFalse(s.isQueryInReaction());
    s.setQuery(rx(EDIT));
    assertFalse(s.isQueryInReaction());
    s.setReaction(rx(HIT));
    assertTrue(s.isQueryInReaction());
    for (Reaction absent : new Reaction[] {null, new Reaction(), rx("C>>"), rx(">>C")}) {
      s.setQuery(absent);
      assertFalse(s.isQueryInReaction());
      s.setQuery(absent, null, null);
      assertFalse(s.isQueryInReaction());
      s.setQuery(rx(EDIT));
      assertTrue(s.isQueryInReaction());
      s.setReaction(absent);
      assertFalse(s.isQueryInReaction());
      s.setReaction(absent, null, null);
      assertFalse(s.isQueryInReaction());
      s.setReaction(rx(HIT));
      assertTrue(s.isQueryInReaction());
    }
    s.setReaction(new byte[0], null, null, null, null);
    assertFalse(s.isQueryInReaction());
    s.setReaction(rx(HIT));
    s.setQuery(bytes("missing delimiter"), null, null, null, null);
    assertFalse(s.isQueryInReaction());
  }

  @Test
  void emptyProduct() throws Exception {
    for (boolean encoded : new boolean[] {true, false})
      for (boolean query : new boolean[] {true, false}) {
        var x = rx("C>>C");
        x.getProduct(0).clear();
        var intact = rx("C>>C");
        var s = setup(query ? x : intact, query ? intact : x, encoded);
        if (PIN) assertThrows(NullPointerException.class, s::isQueryInReaction);
        else assertFalse(s.isQueryInReaction());
        put(s, rx("C>>C"), query, encoded);
        assertTrue(s.isQueryInReaction());
      }
  }

  @Test
  void emptyReactant() throws Exception {
    for (boolean encoded : new boolean[] {true, false}) {
      var x = rx("C>>C");
      x.getReactant(0).clear();
      assertFalse(setup(x, rx("C>>C"), encoded).isQueryInReaction());
      assertFalse(setup(rx("C>>C"), x, encoded).isQueryInReaction());
      assertTrue(setup(rx("C>>C"), rx("C>>C"), encoded).isQueryInReaction());
    }
  }

  @Test
  void unmappedDelta() throws Exception {
    for (String q : List.of("[CH3:1]Br>>[CH3:1]O", "[CH3:1]Br.[OH-]>>[CH3:1]O.[Br-]", "CBr>>CO")) {
      check(q, "[CH3:7]Br.[OH-]>>[CH3:7]O.[Br-]", DEFAULT, true);
      check(q, HYDROLYSIS, DEFAULT, !PIN);
      check(q, "[Br:2][CH3:7].[OH-:3]>>[Br-:2].[OH:3][CH3:7]", DEFAULT, !PIN);
    }
    int expected = 0, actual = 0;
    for (int q = 0; q < 8; q++)
      for (int t = 0; t < 8; t++)
        for (String x : List.of("Cl", "Br"))
          for (String y : List.of("Cl", "Br"))
            for (boolean reverse : new boolean[] {true, false}) {
              Reaction query = substitution(q, x, false), target = substitution(t, y, reverse);
              // Each element occurs once. Every query map must have a target counterpart.
              boolean hit = x.equals(y) && (q & ~t) == 0;
              if (hit) expected++;
              // On the pin, extra target maps at the two changing terminal atoms suppress hits.
              boolean observed = hit && ((t & ~q) & 6) == 0;
              boolean found = setup(query, target, false).isQueryInReaction();
              assertEquals(PIN ? observed : hit, found, "query mask " + q + ", target mask " + t);
              if (found) actual++;
            }
    assertEquals(108, expected);
    assertEquals(PIN ? 48 : 108, actual);
  }

  private static String map(int mask, int bit) {
    return (mask & bit) == 0 ? "" : ":" + (bit + 5);
  }

  private static Reaction substitution(int mask, String halogen, boolean reverse) throws Exception {
    String c = "[CH3" + map(mask, 1) + "]",
        x = "[" + halogen + map(mask, 2) + "]",
        oh = "[OH-" + map(mask, 4) + "]";
    String ion = "[" + halogen + "-" + map(mask, 2) + "]", out = "[OH" + map(mask, 4) + "]";
    Reaction r =
        rx(
            reverse
                ? oh + "." + x + c + ">>" + ion + "." + out + c
                : c + x + "." + oh + ">>" + c + out + "." + ion);
    assertEquals(mask != 0, r.isMapped());
    return r;
  }

  @Test
  void mappedDelta() throws Exception {
    assertTrue(rx(HYDROLYSIS).isMapped());
    check(HYDROLYSIS, HYDROLYSIS, DEFAULT, true);
    check(HYDROLYSIS, "[CH3:7]Br.[OH-]>>[CH3:7]O.[Br-]", DEFAULT, false);
    check("[CH3:1]Br>>[CH3:1]O", "[CH3:7][Cl:2].[OH-:3]>>[CH3:7][OH:3].[Cl-:2]", DEFAULT, false);
    check("[CH3:1]Br>>[CH3:1]O", "[CH3:7]Br>>C[CH2:7]O", DEFAULT, false);
    check("[CH3:1]O>>[CH2:1]=O", HIT, DEFAULT, true);
    check("CO>>C=O", HIT, DEFAULT, true);
  }

  @Test
  void productMode() throws Exception {
    check("C>>C", "C>>[13CH4]", SSSearcher.cMatchAtomMass, false);
    check("C>>N", "C>>[NH4+]", SSSearcher.cMatchAtomCharge, false);
    check(
        "[CH4:1]>>[CH4:1].O",
        "[CH4:7]>>[CH4:7].[18OH2]",
        DEFAULT | SSSearcher.cMatchAtomMass,
        false);
  }

  @Test
  void modeControls() throws Exception {
    check("C>>C", "C>>[13CH4]", DEFAULT, true);
    check("C>>N", "C>>[NH4+]", DEFAULT, true);
    check("C>>C", "[13CH4]>>C", SSSearcher.cMatchAtomMass, false);
    check("N>>C", "[NH4+]>>C", SSSearcher.cMatchAtomCharge, false);
    check("C>>C", "C>>C", DEFAULT | SSSearcher.cMatchAtomMass | SSSearcher.cMatchAtomCharge, true);
    check("[CH4:1]>>[CH4:1]", "[CH4:7]>>[13CH4:7]", SSSearcher.cMatchAtomMass, false);
  }

  @Test
  void directionAndMapping() throws Exception {
    for (String t :
        List.of(EDIT, HIT, "[OH:10][CH3:9]>>[O:10]=[CH2:9]", "C[CH:3]([OH:9])C>>C[C:3](C)=[O:9]"))
      check(EDIT, t, DEFAULT, true);
    for (String t :
        List.of(
            BACK,
            "[CH3:1][OH:2]>>[CH3:1][OH:2]",
            "CO>>C=O",
            "[CH3:1]O>>[CH2:1]=O",
            "[CH3:1][NH2:2]>>[CH2:1]=[NH:2]")) check(EDIT, t, DEFAULT, false);
    check("[CH4:1].[OH2:2]>>[CH3:1][OH:2]", "[OH2:4].[CH4:3]>>[OH:4][CH3:3]", DEFAULT, true);
    check("[CH3:1][OH:2]>>[CH4:1].[OH2:2]", "[OH:4][CH3:3]>>[OH2:4].[CH4:3]", DEFAULT, true);
  }

  @Test
  void pairedEmbeddings() throws Exception {
    // Both products now have matching atom features. Require each mapped edge itself.
    String reactants = "[CH3:1][OH:2].[CH3:3][OH:4]>>";
    check(EDIT, reactants + "[CH2:1]=[O:4].[CH2:3]=[O:2]", DEFAULT, false);
    check(EDIT, reactants + "[CH2:1]=[O:2].[CH2:3]=[O:4]", DEFAULT, true);
    // Exactly one of two C-O pairs is oxidized. Its two product maps must share a reactant edge.
    for (int c : new int[] {1, 3})
      for (int o : new int[] {2, 4})
        for (boolean reverse : new boolean[] {false, true}) {
          String a = "[CH3:1][OH:2]", b = "[CH3:3][OH:4]";
          String t =
              (reverse ? b + "." + a : a + "." + b)
                  + ">>[CH2:"
                  + c
                  + "]=[O:"
                  + o
                  + "].[CH3:"
                  + (4 - c)
                  + "][OH:"
                  + (6 - o)
                  + "]";
          assertTrue(rx(t).isMapped());
          check(EDIT, t, DEFAULT, o == c + 1);
        }
  }

  @Test
  void bufferReuse() throws Exception {
    var s = new SRSearcher();
    String q = EDIT.replace(">>", ".F>>") + ".F";
    String hit = HIT.replace(">>", ".F>>") + ".F";
    for (int i = 0; i < 2; i++) {
      for (boolean encoded : new boolean[] {true, false}) {
        put(s, rx(q), true, encoded);
        put(s, rx(hit), false, !encoded);
        assertTrue(s.isQueryInReaction());
        put(s, rx(HIT), false, encoded);
        assertFalse(s.isQueryInReaction());
        put(s, rx(EDIT), true, !encoded);
        assertTrue(s.isQueryInReaction());
        put(s, rx(BACK), false, encoded);
        assertFalse(s.isQueryInReaction());
        s.stop();
        s.setQuery(rx(q).getMergedCopy());
        s.setReaction(rx(hit).getMergedCopy());
        assertTrue(s.isQueryInReaction());
      }
    }
  }

  @Test
  void fragmentFlags() throws Exception {
    var q = rx(EDIT);
    var t = rx(HIT);
    var s = setup(q, t, false);
    assertTrue(q.getReactant(0).isFragment());
    assertTrue(q.getProduct(0).isFragment());
    assertFalse(t.getReactant(0).isFragment());
    assertFalse(t.getProduct(0).isFragment());
    assertTrue(s.isQueryInReaction());
    q = rx(HYDROLYSIS);
    s.setQuery(q);
    assertEquals(2, q.getReactants());
    assertEquals(2, q.getProducts());
    for (int i = 0; i < q.getMolecules(); i++) assertFalse(q.getMolecule(i).isFragment());
    s.setReaction(rx(HYDROLYSIS));
    assertTrue(s.isQueryInReaction());
  }

  @Test
  void atomFeatures() throws Exception {
    var q = rx(EDIT);
    q.setFragment(true);
    q.getReactant(0).setAtomQueryFeature(0, Molecule.cAtomQFMoreNeighbours, true);
    for (boolean encoded : new boolean[] {false, true}) {
      assertTrue(setup(q, rx(HIT), encoded).isQueryInReaction());
      assertFalse(setup(q, rx(EDIT), encoded).isQueryInReaction());
    }
    var excluded = rx("[CH3:1]Cl>>[CH4:1]");
    excluded.setFragment(true);
    excluded.getReactant(0).setAtomQueryFeature(1, Molecule.cAtomQFExcludeGroup, true);
    for (boolean encoded : new boolean[] {true, false}) {
      assertTrue(setup(excluded, rx("[CH4:7]>>[CH4:7]"), encoded).isQueryInReaction());
      assertFalse(setup(excluded, rx("[CH3:7]Cl>>[CH3:7]Cl"), encoded).isQueryInReaction());
    }
  }

  @Test
  void bondFeatures() throws Exception {
    var q = rx(EDIT);
    q.setFragment(true);
    q.getProduct(0)
        .setBondQueryFeature(0, Molecule.cBondTypeSingle | Molecule.cBondTypeDouble, true);
    for (boolean encoded : new boolean[] {false, true}) {
      assertTrue(setup(q, rx(HIT), encoded).isQueryInReaction());
      assertTrue(setup(q, rx("[CH3:7][OH:8]>>[CH3:7][OH:8]"), encoded).isQueryInReaction());
      assertFalse(setup(q, rx(BACK), encoded).isQueryInReaction());
    }
  }

  @Test
  void bitScreens() throws Exception {
    var s = new SRSearcher();
    var q = rx(EDIT);
    var t = rx(HIT);
    for (int i : new int[] {0, 7})
      for (long bit : new long[] {1, Long.MIN_VALUE}) {
        long[] need = new long[8];
        need[i] = bit;
        long[] zero = new long[8];
        s.setQuery(q, need, need);
        s.setReaction(t, zero, need);
        assertFalse(s.isQueryInReaction());
        s.setReaction(t, need, zero);
        assertFalse(s.isQueryInReaction());
        s.setReaction(t, need, need);
        assertTrue(s.isQueryInReaction());
        s.setReaction(t, null, zero);
        assertTrue(s.isQueryInReaction());
        s.setReaction(rx(BACK), need, need);
        assertFalse(s.isQueryInReaction());
        s.setReaction(t, zero, zero);
        s.setQuery(q);
        assertTrue(s.isQueryInReaction());
      }
  }

  @Test
  void realScreens() throws Exception {
    var f = DescriptorHandlerLongFFP512.getDefaultInstance();
    var q = rx(EDIT);
    q.setFragment(true);
    var qr = f.createDescriptor(q.getReactant(0));
    var qp = f.createDescriptor(q.getProduct(0));
    assertEquals(8, qr.length);
    assertFalse(Arrays.equals(qr, qp));
    for (String text : List.of(HIT, BACK)) {
      var t = rx(text);
      var tr = f.createDescriptor(t.getReactant(0));
      var tp = f.createDescriptor(t.getProduct(0));
      var a = ReactionEncoder.encode(q, false);
      var b = ReactionEncoder.encode(t, false);
      var s = new SRSearcher();
      s.setQuery(bytes(a[0]), bytes(a[1]), null, qr, qp);
      s.setReaction(bytes(b[0]), bytes(b[1]), null, tr, tp);
      assertEquals(text.equals(HIT), s.isQueryInReaction());
      s.setQuery(q, qr, qp);
      s.setReaction(t, tr, tp);
      assertEquals(text.equals(HIT), s.isQueryInReaction());
    }
  }
}
