import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.*;
import java.io.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.parallel.*;

@ResourceLock(Resources.SYSTEM_OUT)
@ResourceLock(Resources.SYSTEM_ERR)
class MCSReactionMappingTest {
  private static final boolean PIN = true;
  private final MCSReactionMapper mapper = new MCSReactionMapper();
  private PrintStream out, err, quiet;
  private ByteArrayOutputStream errors;

  @BeforeEach
  void redirect() {
    out = System.out;
    err = System.err;
    errors = new ByteArrayOutputStream();
    quiet = new PrintStream(OutputStream.nullOutputStream());
    System.setOut(quiet);
    System.setErr(new PrintStream(errors));
  }

  @AfterEach
  void restore() {
    PrintStream log = System.err;
    System.setOut(out);
    System.setErr(err);
    quiet.close();
    log.close();
    assertEquals("", errors.toString());
  }

  private void diagnostic(String expected) {
    assertTrue(errors.toString().contains(expected), errors::toString);
    errors.reset();
  }

  private static StereoMolecule model(String s) {
    var p = new SmilesParser();
    p.setRandomSeed(42);
    var m = p.parseMolecule(s);
    assertNotNull(m, s);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static Reaction pair(String a, String b) {
    var r = new Reaction();
    r.addReactant(model(a));
    r.addProduct(model(b));
    return r;
  }

  private static int[] labels(StereoMolecule m) {
    int[] maps = new int[m.getAllAtoms()];
    Arrays.setAll(maps, m::getAtomMapNo);
    return maps;
  }

  private static void check(Reaction r, int... productIndex) {
    var a = r.getReactant(0);
    var b = r.getProduct(0);
    var used = new HashSet<Integer>();
    assertEquals(productIndex.length, a.getAllAtoms());
    for (int i = 0; i < productIndex.length; i++) {
      int p = productIndex[i], k = a.getAtomMapNo(i);
      if (p < 0) {
        assertEquals(0, k);
        continue;
      }
      assertTrue(k > 0 && used.add(k));
      assertTrue(a.isAutoMappedAtom(i) && b.isAutoMappedAtom(p));
      assertEquals(k, b.getAtomMapNo(p));
      assertEquals(a.getAtomicNo(i), b.getAtomicNo(p));
    }
    for (int i = 0; i < b.getAllAtoms(); i++)
      if (b.getAtomMapNo(i) != 0) assertTrue(used.remove(b.getAtomMapNo(i)));
    assertTrue(used.isEmpty());
  }

  private void runMap(Reaction r) {
    IReactionMapper mapping = mapper;
    assertSame(r, mapping.mapReaction(r, new SSSearcher()));
  }

  @Test
  void defaultSearcher() {
    for (boolean shortcut : new boolean[] {true, false}) {
      var r = pair("CO", "OC");
      var result = shortcut ? mapper.matchReaction(r) : mapper.mapReaction(r, null);
      if (PIN) {
        assertNull(result);
        diagnostic("MCSReactionMapper.findMatches");
        check(r, -1, -1);
      } else {
        assertSame(r, result);
        check(r, 1, 0);
      }
    }
  }

  @Test
  void suppliedSearcher() {
    var r = pair("CO", "OC");
    var left = r.getReactant(0);
    var right = r.getProduct(0);
    runMap(r);
    assertSame(left, r.getReactant(0));
    assertSame(right, r.getProduct(0));
    check(r, 1, 0);
    int[] maps = labels(left);
    runMap(r);
    assertArrayEquals(maps, labels(left));
    check(r, 1, 0);
    var veto =
        new SSSearcher() {
          int seen;

          @Override
          public boolean areAtomsSimilar(int i, int j) {
            seen++;
            return false;
          }
        };
    mapper.removeMapping(r);
    assertSame(r, mapper.mapReaction(r, veto));
    assertTrue(veto.seen > 0);
    check(r, -1, -1);
  }

  @Test
  void noCommonBond() {
    for (var r : List.of(new Reaction(), pair("C", "C"), pair("CC", "CN"), pair("N#N", "O=O"))) {
      assertSame(r, mapper.matchReaction(r));
      for (int i = 0; i < r.getMolecules(); i++)
        assertArrayEquals(new int[r.getMolecule(i).getAllAtoms()], labels(r.getMolecule(i)));
    }
    var r = pair("CCO", "CC=O");
    runMap(r);
    // The two carbon positions cannot be distinguished by the common C-C edge alone.
    var a = labels(r.getReactant(0));
    var b = labels(r.getProduct(0));
    assertEquals(0, a[2]);
    assertEquals(0, b[2]);
    assertEquals(Set.of(1, 2), Set.of(a[0], a[1]));
    assertEquals(Set.of(1, 2), Set.of(b[0], b[1]));
  }

  private static int expectedSize(String a, String b) {
    String reversed = new StringBuilder(b).reverse().toString();
    for (int n = Math.min(a.length(), b.length()); n >= 2; n--)
      for (int i = 0; i + n <= a.length(); i++) {
        String sub = a.substring(i, i + n);
        if (b.contains(sub) || reversed.contains(sub)) return n;
      }
    return 0;
  }

  @Test
  void shortPaths() {
    var words = new ArrayList<String>();
    for (char a : "CNO".toCharArray())
      for (char b : "CNO".toCharArray()) {
        words.add("" + a + b);
        for (char c : "CNO".toCharArray()) words.add("" + a + b + c);
      }
    for (String l : words)
      for (String p : words) {
        var r = pair(l, p);
        runMap(r);
        int[] left = labels(r.getReactant(0)), right = labels(r.getProduct(0));
        int[] targets = new int[left.length];
        Arrays.fill(targets, -1);
        int count = 0, lastLeft = -1, lastRight = -1;
        for (int i = 0; i < left.length; i++)
          if (left[i] != 0) {
            int j = 0;
            while (j < right.length && right[j] != left[i]) j++;
            assertTrue(j < right.length);
            if (count > 0) {
              assertEquals(1, i - lastLeft);
              assertEquals(1, Math.abs(j - lastRight));
            }
            lastLeft = i;
            lastRight = j;
            targets[i] = j;
            count++;
          }
        assertEquals(expectedSize(l, p), count, l + " to " + p);
        check(r, targets);
      }
  }

  private static final int[][] PERMS = {
    {0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}
  };

  @Test
  void components() {
    String[] left = {"CO", "CCN", "FCCl"}, right = {"OC", "NCC", "ClCF"};
    for (int[] x : PERMS)
      for (int[] y : PERMS) {
        var r = new Reaction();
        for (int i : x) r.addReactant(model(left[i]));
        for (int i : y) r.addProduct(model(right[i]));
        runMap(r);
        var all = new HashSet<Integer>();
        for (int i = 0; i < 3; i++) {
          int j = 0;
          while (y[j] != x[i]) j++;
          var a = r.getReactant(i);
          var b = r.getProduct(j);
          for (int k = 0; k < a.getAllAtoms(); k++) {
            int map = a.getAtomMapNo(k);
            assertTrue(map > 0 && all.add(map));
            assertEquals(map, b.getAtomMapNo(b.getAllAtoms() - k - 1));
          }
        }
        assertEquals(8, all.size());
      }
  }

  @Test
  void tetrahedralCenters() {
    var a = "F[C@H](Cl)Br";
    for (String b : List.of("Br[C@H](Cl)F", "Br[C@@H](Cl)F")) {
      var r = pair(a, b);
      var u = r.getReactant(0);
      var v = r.getProduct(0);
      String id = u.getIDCode(), other = v.getIDCode();
      runMap(r);
      check(r, 3, 1, 2, 0);
      u.ensureHelperArrays(cHelperCIP);
      v.ensureHelperArrays(cHelperCIP);
      assertEquals(cAtomCIPParityRorM, u.getAtomCIPParity(1));
      boolean same = b.contains("@@");
      assertEquals(same ? cAtomCIPParityRorM : cAtomCIPParitySorP, v.getAtomCIPParity(1));
      assertEquals(same, id.equals(other));
      assertEquals(id, u.getIDCode());
      assertEquals(other, v.getIDCode());
    }
  }

  @Test
  void alkene() {
    for (String b : List.of("Cl/C=C/F", "Cl/C=C\\F")) {
      var r = pair("F/C=C/Cl", b);
      runMap(r);
      check(r, 3, 2, 1, 0);
      for (int i = 0; i < 2; i++) {
        var m = r.getMolecule(i);
        m.ensureHelperArrays(cHelperCIP);
        assertEquals(
            i == 0 || b.endsWith("/F") ? cBondCIPParityEorP : cBondCIPParityZorM,
            m.getBondCIPParity(m.getBond(1, 2)));
      }
    }
  }

  @Test
  void isotopeDirection() {
    var r = pair("C[13CH3]", "[13CH3]C");
    runMap(r);
    check(r, 1, 0);
    assertEquals(13, r.getReactant(0).getAtomMass(1));
    assertEquals(13, r.getProduct(0).getAtomMass(0));
    var forward = pair("CO", "[13CH3]O");
    runMap(forward);
    check(forward, 0, 1);
    var reverse = pair("[13CH3]O", "CO");
    runMap(reverse);
    check(reverse, -1, -1);
    var strict =
        new SSSearcher() {
          @Override
          public boolean areAtomsSimilar(int i, int j) {
            return mMolecule.getAtomMass(i) == mFragment.getAtomMass(j)
                && super.areAtomsSimilar(i, j);
          }
        };
    mapper.removeMapping(forward);
    assertSame(forward, mapper.mapReaction(forward, strict));
    check(forward, -1, -1);
  }

  @Test
  void manualLabels() {
    var r = pair("CCO", "CC=O");
    var c = model("Cl");
    r.addCatalyst(c);
    c.setAtomMapNo(0, 27, false);
    for (int i = 0; i < 2; i++) {
      r.getMolecule(i).setAtomMapNo(0, 19, false);
      r.getMolecule(i).setAtomMapNo(2, 23, false);
    }
    runMap(r);
    for (int i = 0; i < 2; i++) {
      var m = r.getMolecule(i);
      assertTrue(m.isAutoMappedAtom(0));
      assertEquals(Set.of(1, 2), Set.of(m.getAtomMapNo(0), m.getAtomMapNo(1)));
      assertEquals(23, m.getAtomMapNo(2));
      assertFalse(m.isAutoMappedAtom(2));
    }
    mapper.removeMapping(r);
    check(r, -1, -1, -1);
    assertEquals(27, c.getAtomMapNo(0));
  }

  @Test
  void rejectedProduct() {
    for (boolean earlier : new boolean[] {false, true}) {
      var r = pair("C=C", "c1ccccc1");
      if (earlier) {
        r.addReactant(model("CCO"));
        r.addProduct(model("OCC"));
      }
      assertNull(mapper.mapReaction(r, new SSSearcher()));
      var a = r.getReactant(0);
      if (PIN) {
        diagnostic("MCSReactionMapper.applySourceMapOnTarget");
        assertEquals(105, a.getAtomicNo(0));
        assertEquals(105, a.getAtomicNo(1));
        assertTrue(a.isFragment());
        if (earlier) assertEquals(106, r.getProduct(1).getAtomicNo(0));
      } else {
        assertFalse(r.isFragment());
        for (int i = 0; i < r.getMolecules(); i++) {
          var m = r.getMolecule(i);
          assertArrayEquals(new int[m.getAllAtoms()], labels(m));
          String expected =
              i == 0 ? "C=C" : i == r.getReactants() ? "c1ccccc1" : i == 1 ? "CCO" : "OCC";
          assertEquals(model(expected).getIDCode(), m.getIDCode());
        }
      }
    }
  }

  private static StereoMolecule alcohol(int[] order, int mass) {
    var m = new StereoMolecule();
    int[] ix = new int[3];
    for (int k : order) ix[k] = m.addAtom(new int[] {6, 8, 1}[k]);
    m.setAtomMass(ix[2], mass);
    m.addBond(ix[0], ix[1], cBondTypeSingle);
    m.addBond(ix[1], ix[2], cBondTypeSingle);
    m.setAtomX(ix[0], -1.5);
    m.setAtomX(ix[2], 0.75);
    m.setAtomY(ix[2], 1.3);
    return m;
  }

  @Test
  void explicitHydrogen() {
    for (int mass : new int[] {0, 2})
      for (int[] x : PERMS)
        for (int[] y : PERMS) {
          var r = new Reaction();
          var a = alcohol(x, mass);
          var b = alcohol(y, mass);
          r.addReactant(a);
          r.addProduct(b);
          runMap(r);
          boolean stripped = PIN && mass == 0;
          assertEquals(3, a.getAllAtoms());
          assertEquals(stripped ? 2 : 3, b.getAllAtoms());
          if (mass == 0) {
            assertEquals(1, a.getAtomicNo(2));
            if (!PIN) {
              assertEquals(1, b.getAtomicNo(2));
              assertEquals(0, b.getAtomMapNo(2));
            }
          } else {
            for (int i = 0; i < 3; i++) {
              assertEquals(new int[] {6, 8, 1}[x[i]], a.getAtomicNo(i));
              assertEquals(new int[] {6, 8, 1}[y[i]], b.getAtomicNo(i));
            }
          }
          int[] target = new int[3];
          for (int i = 0; i < 3; i++) {
            int z = a.getAtomicNo(i);
            if (z == 1) {
              assertEquals(mass, a.getAtomMass(i));
              if (mass == 0) {
                target[i] = -1;
                continue;
              }
            }
            int j = 0;
            while (j < b.getAllAtoms() && b.getAtomicNo(j) != z) j++;
            assertTrue(j < b.getAllAtoms());
            target[i] = j;
            if (z == 1) assertEquals(mass, b.getAtomMass(j));
          }
          check(r, target);
          assertTrue(r.isMapped());
        }
    // A manual label on the plain hydrogen must move with the atom.
    var r = new Reaction();
    for (int i = 0; i < 2; i++) {
      var m = alcohol(PERMS[4], 0);
      m.setAtomMapNo(0, 51, false);
      if (i == 0) r.addReactant(m);
      else r.addProduct(m);
    }
    runMap(r);
    assertEquals(51, r.getReactant(0).getAtomMapNo(2));
    if (PIN) assertEquals(2, r.getProduct(0).getAllAtoms());
    else {
      assertEquals(51, r.getProduct(0).getAtomMapNo(2));
      assertFalse(r.getProduct(0).isAutoMappedAtom(2));
    }
  }

  @Test
  void coldCopies() {
    for (String text : List.of("CO", "N#N", "[2H]CO", "F[C@H](Cl)Br")) {
      var r = new Reaction(pair(text, text));
      runMap(r);
      assertTrue(r.isMapped());
      assertEquals(model(text).getIDCode(), r.getReactant(0).getIDCode());
      assertEquals(model(text).getIDCode(), r.getProduct(0).getIDCode());
    }
  }

  @Test
  void queryState() {
    for (String product : List.of("CO", "NN")) {
      var r = pair("CO", product);
      var m = r.getReactant(0);
      m.setAtomQueryFeature(1, cAtomQFNot0Hydrogen, true);
      m.ensureHelperArrays(cHelperCIP);
      runMap(r);
      assertEquals(!PIN, m.isFragment());
      assertEquals(PIN ? 0 : cAtomQFNot0Hydrogen, m.getAtomQueryFeatures(1));
      if (product.equals("CO")) check(r, 0, 1);
      else check(r, -1, -1);
      mapper.resetFragments(r);
      assertFalse(m.isFragment());
      assertEquals(0, m.getAtomQueryFeatures(1));
    }
    var r = pair("CO", "NN");
    var m = r.getReactant(0);
    m.setAtomList(0, new int[] {6, 7});
    m.setBondQueryFeature(0, cBondQFRing, true);
    m.ensureHelperArrays(cHelperCIP);
    runMap(r);
    check(r, -1, -1);
    if (PIN) assertNull(m.getAtomList(0));
    else assertArrayEquals(new int[] {6, 7}, m.getAtomList(0));
    assertEquals(PIN ? 0 : cBondQFRing, m.getBondQueryFeatures(0));
  }

  @Test
  void valence() {
    var r = pair("[C]C", "[C]C");
    int abnormal = r.getReactant(0).getAtomAbnormalValence(0);
    assertEquals(1, abnormal);
    runMap(r);
    for (int i = 0; i < 2; i++)
      assertEquals(PIN ? -1 : 1, r.getMolecule(i).getAtomAbnormalValence(0));
  }

  @Test
  void repeatedPair() {
    var r = pair("CO", "OC");
    for (int i = 0; i < 2; i++) {
      r.getReactant(0).setAtomMass(i, 513 + i);
      r.getProduct(0).setAtomMass(1 - i, 513 + i);
    }
    // Historical editor convention. Stop deterministically before a third assignment.
    var searcher =
        new SSSearcher() {
          int lookups;

          @Override
          public void setMol(StereoMolecule f, StereoMolecule m) {
            if (++lookups > 4) throw new IllegalStateException("third assignment");
            super.setMol(f, m);
          }

          @Override
          public boolean areAtomsSimilar(int a, int b) {
            if (mMolecule.getAtomMass(a) > 512 || mFragment.getAtomMass(b) > 512)
              return mMolecule.getAtomMass(a) == mFragment.getAtomMass(b);
            return super.areAtomsSimilar(a, b);
          }
        };
    var result = mapper.mapReaction(r, searcher);
    if (PIN) {
      assertNull(result);
      diagnostic("third assignment");
      assertEquals(5, searcher.lookups);
      assertArrayEquals(new int[] {3, 4}, labels(r.getReactant(0)));
    } else {
      assertSame(r, result);
      check(r, 1, 0);
      assertArrayEquals(new int[] {1, 2}, labels(r.getReactant(0)));
    }
  }

  private static boolean duplicate(Reaction r) {
    Set<Integer> used = new HashSet<>();
    for (int i = 0; i < r.getMolecules(); i++) {
      if (i == r.getReactants()) used.clear();
      for (int label : labels(r.getMolecule(i))) if (label != 0 && !used.add(label)) return true;
    }
    return false;
  }

  @Test
  void remapReordered() throws Exception {
    // Swapping identical ends changes indexing, with no edits to old labels.
    var r = pair("CCC", "CC");
    runMap(r);
    assertArrayEquals(new int[] {1, 2, 0}, labels(r.getReactant(0)));
    r.getReactant(0).swapAtoms(0, 2);
    assertArrayEquals(new int[] {0, 2, 1}, labels(r.getReactant(0)));
    new Reaction(r).validateMapping();
    runMap(r);
    assertArrayEquals(new int[] {1, 2, PIN ? 1 : 0}, labels(r.getReactant(0)));
    if (PIN) {
      var ex = assertThrows(Exception.class, () -> new Reaction(r).validateMapping());
      assertTrue(ex.getMessage().contains("Duplicate mapping no in reactants"));
    } else {
      check(r, 0, 1, -1);
      new Reaction(r).validateMapping();
    }
  }

  @Test
  void chainRemapping() throws Exception {
    int total = 0, bad = 0;
    for (int n = 3; n <= 6; n++)
      for (int k = 2; k < n; k++)
        for (int side = 0; side < 2; side++)
          for (int i = 0; i < n; i++)
            for (int j = i + 1; j < n; j++) {
              var r = pair("C".repeat(side == 0 ? n : k), "C".repeat(side == 1 ? n : k));
              runMap(r);
              r.getMolecule(side).swapAtoms(i, j);
              assertFalse(duplicate(r));
              new Reaction(r).validateMapping();
              var cleared = new Reaction(r);
              mapper.removeMapping(cleared);
              runMap(cleared);
              assertFalse(duplicate(cleared));
              new Reaction(cleared).validateMapping();
              runMap(r);
              total++;
              if (duplicate(r)) bad++;
              else
                for (int m = 0; m < 2; m++)
                  assertArrayEquals(labels(cleared.getMolecule(m)), labels(r.getMolecule(m)));
            }
    assertEquals(210, total);
    assertEquals(PIN ? 74 : 0, bad);
  }

  @Test
  void clearVersusRetain() {
    for (boolean auto : new boolean[] {false, true})
      for (boolean clear : new boolean[] {false, true}) {
        var r = pair("OCC", "O=CC");
        for (int i = 0; i < 2; i++) r.getMolecule(i).setAtomMapNo(0, 7, auto);
        if (clear) mapper.removeMapping(r);
        runMap(r);
        boolean kept = !clear && (!auto || PIN);
        for (int i = 0; i < 2; i++) {
          var m = r.getMolecule(i);
          assertEquals(kept ? 7 : 0, m.getAtomMapNo(0));
          assertEquals(kept && auto, m.isAutoMappedAtom(0));
          assertEquals(Set.of(1, 2), Set.of(m.getAtomMapNo(1), m.getAtomMapNo(2)));
        }
      }
    var veto =
        new SSSearcher() {
          @Override
          public boolean areAtomsSimilar(int i, int j) {
            return false;
          }
        };
    var r = pair("CO", "OC");
    runMap(r);
    assertSame(r, mapper.mapReaction(r, veto));
    check(r, 1, 0);
  }

  @Test
  void retainedManualNumbers() throws Exception {
    for (int number : new int[] {1, 2, 3, 27})
      for (boolean clear : new boolean[] {false, true}) {
        var r = pair("OCC", "O=CC");
        for (int i = 0; i < 2; i++) r.getMolecule(i).setAtomMapNo(0, number, false);
        if (clear) mapper.removeMapping(r);
        runMap(r);
        boolean overlap = !clear && number <= 2;
        assertEquals(PIN && overlap, duplicate(r));
        for (int i = 0; i < 2; i++) {
          var m = r.getMolecule(i);
          assertEquals(clear ? 0 : number, m.getAtomMapNo(0));
          assertFalse(m.isAutoMappedAtom(0));
          var labels = new HashSet<Integer>();
          for (int k = 1; k <= 2; k++) {
            assertTrue(m.isAutoMappedAtom(k));
            assertTrue(labels.add(m.getAtomMapNo(k)));
          }
          assertEquals(overlap && !PIN ? Set.of(3, 3 - number) : Set.of(1, 2), labels);
        }
        if (!overlap || !PIN) new Reaction(r).validateMapping();
      }
    // An untouched label may also be carried by another participant.
    var r = pair("CO", "OC");
    for (int i : new int[] {1, 2, 4}) {
      var a = model("Cl");
      a.setAtomMapNo(0, i, false);
      r.addReactant(a);
      r.addProduct(new StereoMolecule(a));
    }
    runMap(r);
    assertArrayEquals(PIN ? new int[] {1, 2} : new int[] {3, 5}, labels(r.getReactant(0)));
    assertEquals(PIN, duplicate(r));
    if (!PIN) new Reaction(r).validateMapping();
  }

  @Test
  void palette() {
    assertNotNull(new CommonSubGraphHelper());
    Set<Integer> colors = new HashSet<>();
    int first = MCSReactionMapper.getNextColor();
    colors.add(first);
    for (int i = 1; i < 6; i++) colors.add(MCSReactionMapper.getNextColor());
    assertEquals(first, MCSReactionMapper.getNextColor());
    assertEquals(
        Set.of(
            cAtomColorBlue,
            cAtomColorRed,
            cAtomColorGreen,
            cAtomColorMagenta,
            cAtomColorOrange,
            cAtomColorDarkGreen),
        colors);
  }
}
