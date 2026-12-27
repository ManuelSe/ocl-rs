import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.mcs.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class CommonSubstructureTest {
  private static final boolean PIN = true;

  private static StereoMolecule molecule(String text) {
    var p = new SmilesParser();
    p.setRandomSeed(93);
    var m = p.parseMolecule(text);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  private static int count(boolean[] mask) {
    int n = 0;
    for (boolean b : mask) if (b) n++;
    return n;
  }

  private static String word(int n, int i, String alphabet) {
    var s = new StringBuilder();
    while (n-- > 0) {
      s.append(alphabet.charAt(i % alphabet.length()));
      i /= alphabet.length();
    }
    return s.toString();
  }

  private static StereoMolecule graph(String s, boolean ring, int shuffle) {
    var m = new StereoMolecule();
    for (int i = 0; i < s.length(); i++) {
      m.addAtom(6 + "CNO".indexOf(s.charAt(i)));
      if (i > 0) m.addBond(i - 1, i, Molecule.cBondTypeSingle);
    }
    if (ring) m.addBond(0, s.length() - 1, Molecule.cBondTypeSingle);
    if (shuffle != 0) {
      m.swapAtoms(0, shuffle % s.length());
      m.swapBonds(0, shuffle % m.getAllBonds());
    }
    m.ensureHelperArrays(Molecule.cHelperRings);
    return m;
  }

  // A connected common subgraph of two simple paths or cycles is a path
  // in either orientation, except when the two full cycles coincide.
  private static int best(String mol, boolean targetRing, String frag, boolean fragmentRing) {
    int limit = Math.min(frag.length(), mol.length());
    if (fragmentRing
        && targetRing
        && mol.length() == frag.length()
        && ((mol + mol).contains(frag)
            || (mol + mol).contains(new StringBuilder(frag).reverse().toString())))
      return mol.length();
    if (fragmentRing) frag += frag;
    if (targetRing) mol += mol;
    String rev = new StringBuilder(mol).reverse().toString();
    for (int n = limit; n > 1; n--)
      for (int i = 0; i + n <= frag.length(); i++) {
        String path = frag.substring(i, i + n);
        if (mol.contains(path) || rev.contains(path)) return n - 1;
      }
    return 0;
  }

  private static void checkMap(
      StereoMolecule target,
      StereoMolecule fragment,
      int[] map,
      boolean[][] masks,
      boolean closure) {
    assertEquals(fragment.getAtoms(), map.length);
    var seen = new HashSet<Integer>();
    var chosen = new boolean[fragment.getAtoms()];
    var edges = new boolean[target.getBonds()];
    for (int b = 0; b < fragment.getBonds(); b++)
      if (masks[1][b]) {
        int a = fragment.getBondAtom(0, b), d = fragment.getBondAtom(1, b);
        chosen[a] = chosen[d] = true;
        int bond = target.getBond(map[a], map[d]);
        assertTrue(bond >= 0);
        assertEquals(fragment.getBondOrder(b), target.getBondOrder(bond));
        edges[bond] = true;
      }
    for (int a = 0; a < map.length; a++) {
      if (!chosen[a]) assertEquals(-1, map[a]);
      else {
        assertTrue(seen.add(map[a]));
        assertEquals(fragment.getAtomicNo(a), target.getAtomicNo(map[a]));
      }
    }
    if (closure) {
      assertEquals(count(edges) + 1, edges.length);
      Arrays.fill(edges, true);
    }
    assertArrayEquals(edges, masks[0]);
  }

  private static void compare(
      MCS c, String a, String b, boolean targetRing, boolean fragmentRing, int shuffle) {
    var m = graph(a, targetRing, shuffle);
    var f = graph(b, fragmentRing, 2 * shuffle + 1);
    int expected = best(a, targetRing, b, fragmentRing);
    boolean open = fragmentRing && !targetRing && expected == b.length() - 1;
    boolean closure = targetRing && !fragmentRing && expected == a.length() - 1;
    int size = PIN && open ? expected - 1 : expected;
    c.set(m, f);
    var sub = c.getMCS();
    boolean[][] masks = c.getMCSBondArray(null, null);
    if (size == 0) {
      assertNull(sub);
      assertNull(masks);
      return;
    }
    assertEquals(size, sub.getBonds());
    assertEquals((double) size / m.getBonds(), c.getScore());
    assertEquals(size, count(masks[1]));
    checkMap(m, f, c.getArrMatchListFrag2Mol(), masks, PIN && closure);
  }

  @Test
  void chains() {
    MCS c = new MCS();
    int total = 0;
    for (int n : new int[] {2, 3, 4})
      for (int a = 0; a < (int) Math.pow(3, n); a++)
        for (int k = 2; k <= Math.min(n, 3); k++)
          for (int b = 0; b < (int) Math.pow(3, k); b++) {
            compare(c, word(n, a, "CNO"), word(k, b, "CNO"), false, false, total++);
          }
    assertEquals(3969, total);
  }

  @Test
  void ringEdges() {
    var c = new MCS(MCS.PAR_CLEAVE_RINGS, new SSSearcher());
    int total = 0;
    for (int mode = 0; mode < 3; mode++)
      for (int n = 3; n <= 4; n++) {
        int length = mode == 0 ? n + 1 : n;
        for (int i = 0; i < 1 << length; i++)
          for (int j = 0; j < 1 << n; j++) {
            compare(c, word(length, i, "CN"), word(n, j, "CN"), mode != 0, mode != 1, i + j);
            total++;
          }
      }
    assertEquals(1280, total);
    for (boolean reverse : List.of(false, true)) {
      var a = molecule(reverse ? "C1CC1" : "C1=CC1");
      var b = molecule(reverse ? "C1=CC1" : "C1CC1");
      c.set(a, b);
      assertEquals(PIN ? 1 : 2, c.getMCS().getBonds());
      var masks = c.getMCSBondArray(null, null);
      checkMap(a, b, c.getArrMatchListFrag2Mol(), masks, false);
    }
    var remainder = new MCSFunctions().getRemainingStructure(molecule("C1CC1"), molecule("CCC"));
    assertEquals(PIN ? 0 : 1, remainder.getBonds());
  }

  @Test
  void ringMode() {
    for (int mode :
        new int[] {MCS.PAR_KEEP_RINGS, MCS.PAR_KEEP_AROMATIC_RINGS, MCS.PAR_CLEAVE_RINGS}) {
      var c = new MCS(mode);
      c.setSSSearcher(new SSSearcher());
      assertEquals(mode == MCS.PAR_KEEP_RINGS, c.isConsiderRings());
      assertEquals(mode == MCS.PAR_KEEP_AROMATIC_RINGS, c.isConsiderAromaticRings());
      c.set(molecule("CCCNN"), molecule("C1CCC1"));
      if (mode == MCS.PAR_KEEP_RINGS) assertNull(c.getMCS());
      else assertEquals(2, c.getMCS().getBonds());
      c.set(molecule("Cc1ccccc1"), molecule("c1ccccc1"));
      assertEquals(6, c.getMCS().getBonds());
    }
  }

  @Test
  void searchReuse() {
    var c = new MCS();
    var m = molecule("CCCO");
    c.set(m, molecule("CCO"));
    assertNotNull(c.getMCSBondArray(null, null));
    int[] map = c.getArrMatchListFrag2Mol();
    assertArrayEquals(new int[] {1, 2, 3}, map);
    assertEquals(2.0 / 3, c.getScore());
    c.set(m, molecule("NNN"));
    assertNull(c.getMCSBondArray(null, null));
    assertNull(c.getMCS());
    if (PIN) assertSame(map, c.getArrMatchListFrag2Mol());
    else assertNull(c.getArrMatchListFrag2Mol());
    assertEquals(PIN ? 2.0 / 3 : 0, c.getScore());
    var fresh = new MCS();
    fresh.set(m, molecule("NNN"));
    assertNull(fresh.getMCS());
    assertNull(fresh.getArrMatchListFrag2Mol());
    if (PIN) assertThrowsExactly(NullPointerException.class, fresh::getScore);
    else assertEquals(0, fresh.getScore());
    c.set(m, molecule("FCN"));
    assertNull(c.getAllCommonSubstructures());
    c.set(m, molecule("NCO"));
    assertNotNull(c.getMCSBondArray(null, null));
    assertEquals(PIN ? 2.0 / 3 : 1.0 / 3, c.getScore());
    assertEquals(1, c.getMCS().getBonds());
    assertEquals(1.0 / 3, c.getScore());
  }

  @Test
  void exclusions() {
    var m = molecule("CCOCCO");
    var f = molecule("CCO");
    var c = new MCS();
    for (int mask = 0; mask < 64; mask++) {
      boolean[] excluded = new boolean[6];
      StringBuilder allowed = new StringBuilder("CCOCCO");
      for (int i = 0; i < 6; i++)
        if ((mask & (1 << i)) != 0) {
          excluded[i] = true;
          allowed.setCharAt(i, '#');
        }
      boolean[] original = excluded.clone();
      c.set(m, f, excluded);
      int size = best(allowed.toString(), false, "CCO", false);
      var masks = c.getMCSBondArray(null, null);
      if (size == 0) assertNull(masks);
      else {
        assertEquals(size, count(masks[0]));
        int[] map = c.getArrMatchListFrag2Mol();
        checkMap(m, f, map, masks, false);
        for (int a : map) if (a >= 0) assertFalse(excluded[a]);
      }
      assertArrayEquals(original, excluded);
    }
  }

  private static int[] permutation(int n, int rank) {
    var list = new ArrayList<Integer>();
    for (int i = 0; i < n; i++) list.add(i);
    int[] order = new int[n];
    for (int i = 0; i < n; i++) {
      order[i] = list.remove(rank % (n - i));
      rank /= (n - i);
    }
    return order;
  }

  @Test
  void disconnected() {
    var m = molecule("FCNO");
    int[][] pairs = {{0, 1}, {2, 3}, {3, 4}};
    int[] zs = {7, 7, 6, 7, 8};
    var c = new MCS();
    for (int i = 0; i < 120; i++)
      for (int j = 0; j < 6; j++) {
        var f = new StereoMolecule();
        int[] id = new int[5];
        for (int a : permutation(5, i)) id[a] = f.addAtom(zs[a]);
        for (int b : permutation(3, j)) f.addBond(id[pairs[b][0]], id[pairs[b][1]], 1);
        f.ensureHelperArrays(Molecule.cHelperRings);
        String before = f.getIDCode();
        c.set(m, f);
        var pre = new boolean[] {true, true, true};
        boolean[][] masks = c.getMCSBondArray(null, i % 2 == 0 ? pre : null);
        if (i % 2 == 0) assertSame(pre, masks[1]);
        assertArrayEquals(new boolean[] {false, true, true}, masks[0]);
        int[] map = c.getArrMatchListFrag2Mol();
        if (PIN) {
          assertArrayEquals(
              i % 2 == 0 ? new boolean[] {true, true, false} : new boolean[] {true, true},
              masks[1]);
          int[] compact = new int[3];
          int pos = 0;
          for (int a : permutation(5, i)) if (a >= 2) compact[pos++] = a - 1;
          assertArrayEquals(compact, map);
        } else {
          assertEquals(3, masks[1].length);
          assertFalse(masks[1][f.getBond(id[0], id[1])]);
          checkMap(m, f, map, masks, false);
        }
        assertEquals(before, f.getIDCode());
        c.set(m, molecule("CNO"));
        assertEquals(2, c.getMCSBondArray(null, null)[1].length);
        assertArrayEquals(new int[] {1, 2, 3}, c.getArrMatchListFrag2Mol());
      }
  }

  @Test
  void largestOnly() {
    var f = molecule("CC.NNO");
    var m = molecule("CCCC");
    var c = new MCS();
    c.set(m, f);
    assertNull(c.getMCS());
    assertNull(c.getMCSBondArray(null, null));
    assertFalse(f.isFragment());
    assertEquals(5, f.getAtoms());
    c.set(m, molecule("CC"));
    assertEquals(1, c.getMCS().getBonds());
  }

  @Test
  void alternateMatches() throws Exception {
    var c = new MCS();
    c.set(molecule("CC.NNO"), molecule("CCNO"));
    var hits = c.getAllCommonSubstructures();
    assertEquals(2, hits.size());
    var labels = new TreeSet<Integer>();
    for (var hit : hits) {
      assertTrue(hit.isFragment());
      assertEquals(1, hit.getBonds());
      labels.add(hit.getAtomicNo(0) + hit.getAtomicNo(1));
    }
    assertEquals(Set.of(12, 15), labels);
    var tools = new MCSFunctions();
    assertEquals(0, tools.getScore(molecule("NN"), molecule("CC")));
    assertEquals(0.5, tools.getScore(molecule("CCO"), molecule("CO")));
    assertEquals(
        1,
        tools
            .getMaximumCommonSubstructure(
                List.of(molecule("CO"), molecule("CCO"), molecule("CCCO")))
            .getBonds());
    assertEquals(1, tools.getRemainingStructure(molecule("CCO"), molecule("CO")).getBonds());
  }

  @Test
  void labeledCandidate() {
    var c = new MCS();
    for (boolean hydrogen : List.of(true, false)) {
      var f = molecule("[NH3+][13CH2]F");
      if (hydrogen) {
        int h = f.addAtom(1);
        f.addBond(0, h, Molecule.cBondTypeSingle);
        f.ensureHelperArrays(Molecule.cHelperRings);
      }
      var m = molecule("[NH3+][13CH2]CC");
      c.set(m, f);
      var common = c.getMCS();
      assertEquals(1, common.getBonds());
      assertEquals(7, common.getAtomicNo(0));
      assertEquals(1, common.getAtomCharge(0));
      assertEquals(6, common.getAtomicNo(1));
      assertEquals(13, common.getAtomMass(1));
      var masks = c.getMCSBondArray(null, null);
      checkMap(m, f, c.getArrMatchListFrag2Mol(), masks, false);
      assertArrayEquals(new boolean[] {true, false}, masks[1]);
      assertEquals(hydrogen ? 4 : 3, f.getAllAtoms());
    }
  }
}
