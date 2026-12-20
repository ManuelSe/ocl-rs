import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.SSSearcher.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.SSSearcher;
import com.actelion.research.chem.SSSearcherWithIndex;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import java.util.*;
import java.util.function.Consumer;
import org.junit.jupiter.api.Test;

class SubstructureAuditTest {
  private static StereoMolecule query(String s) {
    var q = Runner.parse(s);
    q.setFragment(true);
    return q;
  }

  private static SSSearcher search(StereoMolecule q, StereoMolecule t) {
    var s = new SSSearcher();
    s.setMol(q, t);
    return s;
  }

  private static int count(SSSearcher s, int mode) {
    return s.findFragmentInMolecule(mode, cDefaultMatchMode);
  }

  private static void permutations(int[] p, int pos, Consumer<int[]> check) {
    if (pos == p.length) check.accept(p);
    for (int i = pos; i < p.length; i++) {
      int a = p[i], b = p[pos];
      p[pos] = a;
      p[i] = b;
      permutations(p, pos + 1, check);
      p[pos] = b;
      p[i] = a;
    }
  }

  private static StereoMolecule carbons(int n) {
    var m = new StereoMolecule();
    for (int i = 0; i < n; i++) m.addAtom(6);
    return m;
  }

  private record Path(int a, int b, int c) {
    int mask() { return (1 << a) | (1 << b) | (1 << c); }
  }

  @Test void pathEmbeddings() {
    // Two triangles joined by one edge. A triangle has six ordered paths on one atom set.
    int[][] edges = {{0,1},{1,2},{2,0},{2,3},{3,4},{4,5},{5,3}};
    permutations(new int[]{0,1,2,3,4,5}, 0, p -> {
      var t = carbons(6);
      var adjacent = new boolean[6][6];
      for (int[] edge : edges) {
        int a = p[edge[0]], b = p[edge[1]];
        adjacent[a][b] = adjacent[b][a] = true;
        t.addBond(a, b, cBondTypeSingle);
      }
      var s = search(query("CCC"), t);
      for (int blocked = 0; blocked <= 2; blocked++) {
        var exclude = new boolean[6];
        if (blocked >= 1) exclude[p[2]] = true;
        if (blocked == 2) exclude[p[3]] = true;
        var paths = new HashSet<Path>();
        var sets = new HashSet<Integer>();
        for (int a : p) for (int b : p) for (int c : p) {
          if (a != c && adjacent[a][b] && adjacent[b][c]
              && !exclude[a] && !exclude[b] && !exclude[c]) {
            var path = new Path(a, b, c);
            paths.add(path);
            sets.add(path.mask());
          }
        }
        assertEquals(blocked == 0 ? 20 : blocked == 1 ? 6 : 0, paths.size());
        assertEquals(blocked == 0 ? 6 : blocked == 1 ? 1 : 0, sets.size());
        for (int mode : new int[]{cCountModeRigorous, cCountModeOverlapping, cCountModeSeparated,
                                   cCountModeFirstMatch, cCountModeExistence}) {
          int n = s.findFragmentInMolecule(mode, cDefaultMatchMode, exclude);
          if (mode == cCountModeExistence || paths.isEmpty()) {
            assertEquals(paths.isEmpty() ? 0 : 1, n);
            assertTrue(s.getMatchList().isEmpty());
            continue;
          }
          assertEquals(n, s.getMatchList().size());
          var found = new HashSet<Path>();
          var masks = new HashSet<Integer>();
          int used = 0;
          for (int[] m : s.getMatchList()) {
            var path = new Path(m[0], m[1], m[2]);
            assertTrue(paths.contains(path));
            assertTrue(found.add(path));
            if (mode != cCountModeRigorous) assertTrue(masks.add(path.mask()));
            if (mode == cCountModeSeparated) assertEquals(0, used & path.mask());
            used |= path.mask();
          }
          if (mode == cCountModeRigorous) assertEquals(paths, found);
          if (mode == cCountModeOverlapping) assertEquals(sets, masks);
          if (mode == cCountModeFirstMatch) assertEquals(1, n);
          if (mode == cCountModeSeparated)
            for (int mask : sets) assertNotEquals(0, used & mask); // maximal, possibly not maximum
        }
      }
    });
  }

  private static SSSearcher butane(int helper) {
    var q = query("CC");
    var t = Runner.parse("CCCC");
    q.ensureHelperArrays(helper);
    t.ensureHelperArrays(helper);
    return search(q, t);
  }

  @Test void symmetryControls() {
    var s = butane(cHelperRings);
    assertEquals(2, count(s, cCountModeUnique));
    assertEquals(3, s.findFragmentInMolecule());
    assertEquals(2, count(s, cCountModeUnique));
    s = butane(cHelperSymmetrySimple);
    assertEquals(3, s.findFragmentInMolecule());
    assertEquals(2, count(s, cCountModeUnique));
    s = search(query("CCC"), Runner.parse("C1CCCCC1"));
    assertEquals(1, count(s, cCountModeUnique));
    assertEquals(6, count(s, cCountModeOverlapping));
    assertEquals(12, count(s, cCountModeRigorous));
    s = search(query("CC"), Runner.parse("CCO"));
    assertEquals(1, count(s, cCountModeUnique));
    s.setFragmentSymmetryConstraints(new int[]{1, 2});
    assertEquals(2, count(s, cCountModeUnique));
  }

  @Test void uniqueAfterOverlap() {
    for (int helper : new int[]{cHelperRings, cHelperParities, cHelperCIP}) {
      var s = butane(helper);
      assertEquals(3, s.findFragmentInMolecule());
      assertEquals(1, count(s, cCountModeUnique)); // substructure-001
    }
    var q = carbons(2);
    q.addBond(0, 1, cBondTypeSingle);
    q.setFragment(true);
    var t = carbons(4);
    for (int i = 1; i < 4; i++) t.addBond(i - 1, i, cBondTypeSingle);
    var s = search(q, t);
    assertEquals(3, s.findFragmentInMolecule());
    assertThrows(NullPointerException.class, () -> count(s, cCountModeUnique));
  }

  private static StereoMolecule smarts(String pattern) {
    var parser = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMARTS
        | SmilesParser.MODE_CREATE_SMARTS_WARNING);
    var q = parser.parseMolecule(pattern);
    assertNotNull(q);
    assertTrue(q.isFragment());
    assertEquals("", parser.getSmartsWarning());
    return q;
  }

  private static void sites(StereoMolecule q, String target, Integer... expected) {
    var s = search(q, Runner.parse(target));
    assertEquals(expected.length, s.findFragmentInMolecule(), target);
    var actual = new HashSet<Integer>();
    for (int[] m : s.getMatchList()) {
      actual.add(m[0]);
      for (int i = 1; i < m.length; i++) assertEquals(-1, m[i]);
    }
    assertEquals(Set.of(expected), actual);
  }

  @Test void anchoredExclusions() {
    sites(smarts("[C;!$(C-O);!$(C-N)]"), "NCCC(O)C(=O)O", 2);
    sites(smarts("[N;!$(N-C=O)]"), "NCCNC(=O)C", 0);
    sites(smarts("[N;!$(N-C=O)]"), "CC(=O)NCCN", 6);
    sites(smarts("[N;!$(N-C=O)]"), "CC(=O)N");
    var q = query("CO");
    q.setAtomQueryFeature(1, cAtomQFExcludeGroup, true);
    sites(q, "CCO", 0);
    sites(q, "CO");
    sites(q, "C", 0);
  }

  @Test void exclusionsOnly() {
    for (String fragment : List.of("C", "CO", "C.O")) {
      var q = query(fragment);
      for (int i = 0; i < q.getAllAtoms(); i++) q.setAtomQueryFeature(i, cAtomQFExcludeGroup, true);
      var t = Runner.parse("N");
      q.ensureHelperArrays(cHelperAll);
      t.ensureHelperArrays(cHelperAll);
      var s = search(q, t);
      for (int mode : new int[]{cCountModeExistence, cCountModeFirstMatch, cCountModeOverlapping,
                                 cCountModeSeparated, cCountModeRigorous, cCountModeUnique}) {
        assertEquals(1, count(s, mode)); // substructure-002
        if (mode != cCountModeExistence)
          assertTrue(Arrays.stream(s.getMatchList().get(0)).allMatch(i -> i == -1));
      }
      var present = Runner.parse(fragment);
      assertEquals(0, search(q, present).findFragmentInMolecule());
      var indexed = new SSSearcherWithIndex();
      indexed.setFragment(q, (long[]) null);
      indexed.setMolecule(t, (long[]) null);
      assertTrue(indexed.isFragmentInMolecule());
      indexed.setMolecule(present, (long[]) null);
      assertFalse(indexed.isFragmentInMolecule());
    }
    var q = query("C.O");
    q.setAtomQueryFeature(0, cAtomQFExcludeGroup, true);
    q.setAtomQueryFeature(1, cAtomQFExcludeGroup, true);
    for (String t : List.of("NCO", "CN", "NO")) {
      assertFalse(search(q, Runner.parse(t)).isFragmentInMolecule());
    }
  }

  @Test void neighborAndChargeFlags() {
    var terminal = query("CC");
    terminal.setAtomQueryFeature(0, cAtomQFNoMoreNeighbours, true);
    var internal = query("CC");
    internal.setAtomQueryFeature(0, cAtomQFMoreNeighbours, true);
    for (String text : List.of("CC(C)C", "C1CCC1", "CC")) {
      var t = Runner.parse(text);
      int ends = text.equals("CC(C)C") ? 3 : text.equals("CC") ? 2 : 0;
      int edges = text.equals("CC(C)C") ? 3 : text.equals("CC") ? 1 : 4;
      assertEquals(ends, count(search(terminal, t), cCountModeRigorous));
      assertEquals(2 * edges - ends, count(search(internal, t), cCountModeRigorous));
    }
    var t = Runner.parse("NCC[NH3+]");
    sites(query("N"), "NCC[NH3+]", 0, 3);
    var s = search(query("N"), t);
    assertEquals(1, s.findFragmentInMolecule(cCountModeRigorous, cDefaultMatchMode | cMatchAtomCharge));
    assertArrayEquals(new int[]{0}, s.getMatchList().get(0));
    var charged = query("N");
    charged.setAtomCharge(0, 1);
    sites(charged, "NCC[NH3+]", 3);
  }

  @Test void atomAndBridgeConstraints() {
    String molecule = "NCCC(O)C(=O)Oc1ccccc1";
    sites(smarts("[c]"), molecule, 8,9,10,11,12,13);
    sites(smarts("[!#6]"), molecule, 0,4,6,7);
    sites(smarts("[#6;!R]"), molecule, 1,2,3,5);
    sites(smarts("[#6;R]"), "CC1CC1", 1,2,3);
    var q = query("NO");
    q.setBondQueryFeature(0, (1 << cBondQFBridgeMinShift) | (1 << cBondQFBridgeSpanShift), true);
    for (int n = 0; n <= 3; n++) {
      var s = search(q, Runner.parse("N" + "C".repeat(n) + "O"));
      if (n == 0 || n == 3) {
        assertEquals(0, s.findFragmentInMolecule());
      } else {
        assertEquals(1, s.findFragmentInMolecule());
        assertArrayEquals(new int[]{0, n + 1}, s.getMatchList().get(0));
        var bridge = new boolean[n + 2];
        Arrays.fill(bridge, 1, n + 1, true);
        assertArrayEquals(bridge, s.getMatchingBridgeBondAtoms(0));
      }
    }
  }

  @Test void tetrahedralOrbits() {
    var strict = query("F[C@](Cl)(Br)I");
    strict.setAtomQueryFeature(1, cAtomQFMatchStereo, true);
    var relaxed = query("F[C@](Cl)(Br)I");
    var x = List.of("F", "Cl", "Br", "I");
    permutations(new int[]{0,1,2,3}, 0, p -> {
      int inversions = 0;
      for (int i = 0; i < 4; i++)
        for (int j = i + 1; j < 4; j++) if (p[i] > p[j]) inversions++;
      for (int winding = 0; winding <= 1; winding++) {
        String text = "%s[C%s](%s)(%s)%s".formatted(x.get(p[0]), winding == 0 ? "@" : "@@",
            x.get(p[1]), x.get(p[2]), x.get(p[3]));
        var t = Runner.parse(text);
        assertEquals((inversions & 1) == winding, search(strict, t).isFragmentInMolecule(), text);
        assertTrue(search(relaxed, t).isFragmentInMolecule());
      }
    });
    assertFalse(search(strict, Runner.parse("FC(Cl)(Br)I")).isFragmentInMolecule());
    assertTrue(search(relaxed, Runner.parse("FC(Cl)(Br)I")).isFragmentInMolecule());
  }

  @Test void alkeneDirection() {
    var q = query("F/C=C/Cl");
    q.setBondQueryFeature(1, cBondQFMatchStereo, true);
    for (String t : List.of("F/C=C/Cl", "Cl/C=C/F", "F\\C=C\\Cl"))
      assertTrue(search(q, Runner.parse(t)).isFragmentInMolecule());
    for (String t : List.of("F/C=C\\Cl", "Cl\\C=C/F")) {
      assertFalse(search(q, Runner.parse(t)).isFragmentInMolecule());
      assertTrue(search(query("F/C=C/Cl"), Runner.parse(t)).isFragmentInMolecule());
    }
  }

  private static String centers(int invert) {
    return "F[C%sH](Cl)[C%sH](Br)[C%sH](I)N".formatted((invert & 1) == 0 ? "@" : "@@",
        (invert & 2) == 0 ? "@" : "@@", (invert & 4) == 0 ? "@" : "@@");
  }

  private static SSSearcher relative(int type, boolean absolute, int invert, int helper) {
    var q = query(centers(0));
    if (absolute) q.setAtomQueryFeature(1, cAtomQFMatchStereo, true);
    for (int i : new int[]{3,5}) {
      q.setAtomQueryFeature(i, cAtomQFMatchStereo, true);
      q.setAtomESR(i, type, 0);
    }
    var t = Runner.parse(centers(invert));
    q.ensureHelperArrays(helper);
    t.ensureHelperArrays(helper);
    assertEquals(cESRTypeAbs, q.getAtomESRType(1));
    assertEquals(type, q.getAtomESRType(3));
    assertEquals(type, q.getAtomESRType(5));
    assertEquals(q.getAtomESRGroup(3), q.getAtomESRGroup(5));
    return search(q, t);
  }

  @Test void relativeOnly() {
    for (int type : new int[]{cESRTypeAnd, cESRTypeOr}) {
      for (int invert = 0; invert < 8; invert++)
        assertEquals((invert & 6) == 0 || (invert & 6) == 6,
            relative(type, false, invert, cHelperAll).isFragmentInMolecule());
      assertFalse(relative(type, true, 1, cHelperAll).isFragmentInMolecule());
    }
  }

  @Test void mixedStereo() {
    for (int type : new int[]{cESRTypeAnd, cESRTypeOr})
      for (int helper : new int[]{cHelperParities, cHelperCIP, cHelperAll})
        for (int invert : new int[]{0,2,4,6}) {
          var s = relative(type, true, invert, helper);
          assertThrows(ArrayIndexOutOfBoundsException.class, s::findFragmentInMolecule); // substructure-003
        }
  }
}
