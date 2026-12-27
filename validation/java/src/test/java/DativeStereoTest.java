import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;

class DativeStereoTest {
  private static final boolean PIN = true;
  private static final int R = cAtomCIPParityRorM, S = cAtomCIPParitySorP;

  private static SmilesParser parser(int mode) {
    var p = new SmilesParser(mode);
    p.setRandomSeed(42);
    return p;
  }

  private static StereoMolecule read(String text, int mode) {
    var m = parser(mode).parseMolecule(text);
    assertNotNull(m, text);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static StereoMolecule read(String text) {
    return read(text, 0);
  }

  private static int site(StereoMolecule m, int z) {
    int found = -1;
    for (int i = 0; i < m.getAtoms(); i++)
      if (m.getAtomicNo(i) == z) {
        assertEquals(-1, found);
        found = i;
      }
    assertTrue(found >= 0);
    return found;
  }

  // The external local order at a root is LP, a, b, c in OCL. Once
  // re-rooted at a the order is a, LP, b, c. Compensate with one flip.
  @Test
  void lonePairRoots() {
    for (String[] forms :
        List.of(
            new String[] {"[P@](C)(CC)C(C)C", "C[P@@](CC)C(C)C"},
            new String[] {"[S@+](C)(CC)C(C)C", "C[S@@+](CC)C(C)C"},
            new String[] {"[S@](=O)(C)CC", "O=[S@@](C)CC"})) {
      var root = read(forms[0]);
      var moved = read(forms[1]);
      assertEquals(S, root.getAtomCIPParity(0));
      assertEquals(root.getIDCode(), moved.getIDCode());
      assertNotEquals(root.getIDCode(), read(forms[1].replace("@@", "@")).getIDCode());
      for (String prefix : List.of("O.", "N.C.")) {
        assertEquals(read(prefix + forms[0]).getIDCode(), read(prefix + forms[1]).getIDCode());
      }
    }
  }

  @Test
  void closurePosition() {
    // Root, ring digit, branch and path. Moving the branch to the
    // incoming position costs two swaps. The marker remains unchanged.
    for (String[] pair :
        List.of(
            new String[] {"[S@]1(=O)CCCO1", "O=[S@]1CCCO1"},
            new String[] {"[P@]1(C)CCCO1", "C[P@]1CCCO1"},
            new String[] {"[S@+]1(C)CCCO1", "C[S@+]1CCCO1"})) {
      String id = read(pair[0]).getIDCode();
      assertEquals(id, read(pair[1]).getIDCode());
      assertEquals(id, read(pair[0].replace("1", "%23")).getIDCode());
      assertNotEquals(id, read(pair[0].replace("@", "@@")).getIDCode());
      assertEquals(id, read(IsomericSmilesCreator.createSmiles(read(pair[0]))).getIDCode());
    }
  }

  @Test
  void fourLigands() {
    // No lone-pair slot. The incoming atom retains first position.
    for (String[] pair :
        List.of(
            new String[] {"[P@](F)(=O)(N)C", "F[P@](=O)(N)C"},
            new String[] {"[P@+](F)(Cl)(Br)I", "F[P@+](Cl)(Br)I"},
            new String[] {"[S@](=O)(=N)(C)CC", "O=[S@](=N)(C)CC"})) {
      assertEquals(read(pair[0]).getIDCode(), read(pair[1]).getIDCode());
      assertNotEquals(read(pair[0]).getIDCode(), read(pair[1].replace("@", "@@")).getIDCode());
    }
  }

  @Test
  void secondaryPhosphineBoundary() {
    // Two non-H neighbours fall below the OCL tetrahedral parity threshold.
    // Explicit D counts as the third. This records a representation limit.
    for (int mode : new int[] {0, SmilesParser.MODE_MAKE_HYDROGEN_EXPLICIT}) {
      for (String text : List.of("C[P@H]CC", "[P@H](C)CC", "C[P@]([H])CC")) {
        var m = read(text, mode);
        assertEquals(2, m.getConnAtoms(site(m, 15)));
        assertEquals(cAtomParityNone, m.getAtomParity(site(m, 15)));
        assertEquals(m.getIDCode(), read(text.replace("@", "@@"), mode).getIDCode());
      }
      assertNotEquals(
          read("C[P@]([2H])CC", mode).getIDCode(), read("C[P@@]([2H])CC", mode).getIDCode());
    }
  }

  private static int arrows(StereoMolecule m) {
    m.ensureHelperArrays(cHelperNeighbours);
    int count = 0;
    for (int b = 0; b < m.getAllBonds(); b++)
      if (m.getBondType(b) == cBondTypeMetalLigand) {
        assertEquals(0, m.getBondOrder(b));
        count++;
      }
    return count;
  }

  private static boolean reaction(String s) {
    return SmilesParser.isReactionSmiles(s.getBytes(StandardCharsets.US_ASCII));
  }

  @Test
  void reactionControls() throws Exception {
    String reverse = "N.[Cu+]>>[Cu+]<-N";
    assertTrue(reaction(reverse));
    var r = parser(0).parseReaction(reverse);
    assertEquals(1, arrows(r.getProduct(0)));
    assertEquals(0, arrows(r.getReactant(0)));
    for (String s : List.of("N->[Cu+]>>N.[Cu+]", "N>N->[Pt]>C")) {
      assertTrue(reaction(s));
      var parsed = parser(0).parseReaction(s);
      assertEquals(
          1, arrows(parsed.getCatalysts() == 1 ? parsed.getCatalyst(0) : parsed.getReactant(0)));
    }
    for (String s : List.of("N->[Cu+]", "N>N->[Pt]", "N>>N->[Cu+]>C", "N>>>N", "N>C>N>C")) {
      assertFalse(reaction(s));
      assertThrows(Exception.class, () -> parser(0).parseReaction(s));
    }
  }

  private static void products(String text, int count, int catalystCount) throws Exception {
    assertTrue(reaction(text));
    var p = parser(0);
    if (PIN) {
      Exception failure = assertThrows(Exception.class, () -> p.parseReaction(text));
      assertEquals("Found more than 2 separators ('>').", failure.getMessage());
    } else {
      var r = p.parseReaction(text);
      assertEquals(1, r.getReactants());
      assertEquals(catalystCount, r.getCatalysts());
      assertEquals(1, r.getProducts());
      assertEquals(count, arrows(r.getProduct(0)));
      assertEquals(read(text.split("(?<!-)>", -1)[2]).getIDCode(), r.getProduct(0).getIDCode());
    }
  }

  @Test
  void productArrow() throws Exception {
    products("N.[Cu+]>>N->[Cu+]", 1, 0);
  }

  @Test
  void productBranches() throws Exception {
    products("N->[Cu+]>N->[Pt]>N->[Cu+]<-N", 2, 1);
    products("NCCN.[Zn+2]>>N1CCN->[Zn+2]<-1", 2, 0);
    products("O.[Pt].N>>O->[Pt]<-N", 2, 0);
  }

  @Test
  void metalNeighbours() {
    String id = read("N->[Cu+]").getIDCode();
    for (String text : List.of("N->[Cu+]", "[Cu+]<-N", "N->1.[Cu+]1", "N1.[Cu+]<-1")) {
      var m = read(text);
      int n = site(m, 7), cu = site(m, 29);
      assertEquals(id, m.getIDCode());
      assertEquals(1, arrows(m));
      assertEquals(0, m.getAllConnAtoms(n));
      assertEquals(1, m.getMetalBondedConnAtoms(n));
      assertEquals(cu, m.getConnAtom(n, 0));
      assertEquals(3, m.getImplicitHydrogens(n));
      assertEquals(1, m.getAtomCharge(cu));
    }
    assertNotEquals(id, read("N.[Cu+]").getIDCode());
  }

  @Test
  void phosphorusExchange() {
    var a = read("F[P@](Cl)(Br)->[Pt]");
    var b = read("F[P@](Cl)(->[Pt])Br");
    assertEquals(1, arrows(a));
    assertEquals(1, arrows(b));
    assertEquals(PIN, a.getIDCode().equals(b.getIDCode()));
    assertEquals(a.getIDCode(), read("F[P@](->[Pt])(Cl)Br").getIDCode());
    assertEquals(!PIN, a.getIDCode().equals(read("[Pt]<-[P@@](F)(Cl)Br").getIDCode()));
  }

  @Test
  void allPhosphorusOrders() {
    String[] names = {"F", "Cl", "Br", "[Pt]"};
    Set<String> ids = new HashSet<>();
    for (int code = 0; code < 24; code++) {
      int n = code;
      var pool = new ArrayList<>(List.of(0, 1, 2, 3));
      int[] p = new int[4];
      int swaps = 0, metal = -1;
      for (int i = 0; i < 4; i++) {
        p[i] = pool.remove(n % (4 - i));
        n /= 4 - i;
        if (p[i] == 3) metal = i;
        for (int j = 0; j < i; j++) if (p[j] > p[i]) swaps++;
      }
      for (int flip = 0; flip <= 1; flip++) {
        String text = names[p[0]] + (p[0] == 3 ? "<-" : "") + "[P" + (flip == 0 ? "@" : "@@") + "]";
        for (int k = 1; k < 4; k++) {
          String ligand = (p[k] == 3 ? "->" : "") + names[p[k]];
          text += k == 3 ? ligand : "(" + ligand + ")";
        }
        var m = read(text);
        assertEquals(1, arrows(m));
        int atom = site(m, 15);
        // OCL's display ranking is Br, Cl, F, virtual site. This checks
        // local geometry, without asserting a metal-complex CIP assignment.
        int expected = (swaps + flip + (PIN ? 3 - metal : 0)) % 2 == 0 ? R : S;
        assertEquals(expected, m.getAtomCIPParity(atom), text);
        assertEquals(
            expected == R, read("F[P@](Cl)(Br)->[Pt]").getIDCode().equals(m.getIDCode()), text);
        ids.add(m.getIDCode());
      }
    }
    assertEquals(2, ids.size());
  }

  private static void roundTrip(String text, int bonds, int mode) {
    var m = read(text, mode);
    assertEquals(bonds, arrows(m));
    String source = m.getIDCode();
    String out = IsomericSmilesCreator.createSmiles(m);
    var copy = read(out);
    assertEquals(PIN ? 0 : bonds, arrows(copy), text);
    assertEquals(!PIN, source.equals(copy.getIDCode()), text);
    assertEquals(source, m.getIDCode());
    assertEquals(out, IsomericSmilesCreator.createSmiles(copy), text);
  }

  @Test
  void emitArrows() {
    for (String s :
        List.of("N->[Cu+]", "[Cu+]<-N", "n1(->[Cu+])ccccc1", "C#N->[Ag+]", "CO->[Zn+2]")) {
      roundTrip(s, 1, 0);
    }
  }

  @Test
  void chelates() {
    roundTrip("N1CCN->[Zn+2]<-1", 2, 0);
    roundTrip("N1CCN->[Pt]2(<-NCCN->2)<-1", 4, 0);
    roundTrip("[Fe+2](<-N)(<-N)(<-N)(<-N)(<-N)<-N", 6, 0);
  }

  @Test
  void retainedHydrogen() {
    for (String s : List.of("[H]N([H])([H])->[Cu+]", "[2H]N->[Cu+]", "[NH3]->[Cu+]")) {
      roundTrip(s, 1, SmilesParser.MODE_MAKE_HYDROGEN_EXPLICIT);
    }
  }

  @Test
  void donorGeometry() {
    for (String s :
        List.of(
            "C/N(->[Pt])=C(/Br)Cl",
            "C/N(->[Pt])=C(\\Br)Cl",
            "C[P@](CC)(C(C)C)->[Pt]",
            "F[P@](Cl)(Br)->[Pt]")) {
      roundTrip(s, 1, 0);
    }
  }

  @Test
  void ambiguousEndpoints() {
    for (String text : List.of("N->[BH3]", "[Pt]->[Cu+]")) {
      var m = read(text);
      assertEquals(1, arrows(m));
      assertEquals(0, arrows(read(IsomericSmilesCreator.createSmiles(m))));
    }
  }
}
