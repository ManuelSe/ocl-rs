import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.mcs.SubStructSearchExhaustiveTreeWalker;
import java.util.*;
import org.junit.jupiter.api.Test;

class TreeWalkTest {
  private static final boolean PIN = true;

  // Small labelled graphs. Zero in the edge matrix means no required bond.
  private record Graph(String labels, int[][] edges) {
    int size() {
      return labels.length();
    }

    StereoMolecule build(boolean query) {
      var m = new StereoMolecule();
      for (char atom : labels.toCharArray())
        m.addAtom(
            switch (atom) {
              case '*' -> 0;
              case 'C' -> 6;
              case 'O' -> 8;
              case 'N' -> 7;
              case 'F' -> 9;
              default -> throw new IllegalArgumentException();
            });
      for (int i = 0; i < size(); i++)
        for (int j = i + 1; j < size(); j++) {
          int order = edges[i][j];
          if (order != 0)
            m.addBond(
                i,
                j,
                switch (order) {
                  case 1 -> Molecule.cBondTypeSingle;
                  case 2 -> Molecule.cBondTypeDouble;
                  case 3 -> Molecule.cBondTypeTriple;
                  default -> throw new IllegalArgumentException();
                });
        }
      m.setFragment(query);
      m.ensureHelperArrays(Molecule.cHelperCIP);
      assertEquals(size(), m.getAtoms());
      return m;
    }
  }

  private static Graph graph(String labels, String... bonds) {
    int[][] e = new int[labels.length()][labels.length()];
    for (String b : bonds) {
      int i = b.charAt(0) - '0', j = b.charAt(2) - '0';
      e[i][j] =
          e[j][i] =
              switch (b.charAt(1)) {
                case '-' -> 1;
                case '=' -> 2;
                case '#' -> 3;
                default -> throw new IllegalArgumentException();
              };
    }
    return new Graph(labels, e);
  }

  private static Graph path(String labels) {
    var g = graph(labels);
    for (int i = 1; i < labels.length(); i++) g.edges[i][i - 1] = g.edges[i - 1][i] = 1;
    return g;
  }

  // Enumerate injections in query index order, independent of roots or traversal.
  private static void embeddings(Graph q, Graph m, int[] image, int at, List<int[]> all) {
    if (at == q.size()) {
      all.add(image.clone());
      return;
    }
    next:
    for (int x = 0; x < m.size(); x++) {
      char a = q.labels.charAt(at);
      if (a != '*' && a != m.labels.charAt(x)) continue;
      for (int j = 0; j < at; j++) {
        if (image[j] == x) continue next;
        int bond = q.edges[at][j];
        if (bond != 0 && bond != m.edges[x][image[j]]) continue next;
      }
      image[at] = x;
      embeddings(q, m, image, at + 1, all);
    }
  }

  private static List<int[]> embeddings(Graph q, Graph m) {
    var out = new ArrayList<int[]>();
    embeddings(q, m, new int[q.size()], 0, out);
    return out;
  }

  private static int search(
      SubStructSearchExhaustiveTreeWalker walker, StereoMolecule query, StereoMolecule target) {
    walker.setMolecule(target);
    walker.setFragment(query);
    return walker.findFragmentInMolecule();
  }

  private static List<int[]> verify(
      SubStructSearchExhaustiveTreeWalker w, Graph query, Graph target, boolean expectOverlap) {
    var all = embeddings(query, target);
    var m = target.build(false);
    var f = query.build(true);
    int n = search(w, f, m);
    assertFalse(w.isMaxCapacityMatchListContainerReached());
    assertEquals(all.isEmpty(), n == 0, query.labels + " in " + target.labels);
    // Prechecks may leave stale rows on the pin. Tested separately below.
    if (query.size() > target.size()) return List.of();
    var rows = w.getMatches();
    assertEquals(expectOverlap, checkRows(all, rows, n), query.labels + " in " + target.labels);
    return rows;
  }

  private static boolean checkRows(List<int[]> all, List<int[]> rows, int n) {
    assertEquals(n, rows.size());
    boolean overlap = false;
    var used = new BitSet();
    for (var row : rows) {
      assertTrue(all.stream().anyMatch(key -> Arrays.equals(key, row)), Arrays.toString(row));
      for (int i : row) {
        overlap |= used.get(i);
        used.set(i);
      }
    }
    // Greedy separation must leave no further disjoint occurrence.
    for (var possible : all) assertTrue(Arrays.stream(possible).anyMatch(used::get));
    return overlap;
  }

  @Test
  void labelledPaths() {
    var w = new SubStructSearchExhaustiveTreeWalker();
    int cases = 0;
    for (int n = 1; n <= 6; n++)
      for (int bits = 0; bits < (1 << n); bits++) {
        var atoms = new StringBuilder();
        for (int i = 0; i < n; i++) atoms.append((bits & (1 << i)) == 0 ? 'C' : 'O');
        var target = path(atoms.toString());
        for (String q : List.of("C", "O", "OC", "CO", "COC", "OCC", "CCO", "COCC")) {
          verify(w, path(q), target, false);
          cases++;
        }
      }
    assertEquals(1008, cases);
  }

  @Test
  void permutations() {
    var w = new SubStructSearchExhaustiveTreeWalker();
    var original = graph("NCCO", "0-1", "1-2", "2=3");
    var permuted = graph("CONC", "2-3", "3-0", "0=1");
    var target = graph("CNCCOC", "0-1", "1-2", "2-3", "3=4", "3-5");
    var reversed = graph("COCCNC", "5-4", "4-3", "3-2", "2=1", "2-0");
    for (var q : List.of(original, permuted))
      for (var m : List.of(target, reversed)) {
        var rows = verify(w, q, m, false);
        assertEquals(1, rows.size());
        assertArrayEquals(embeddings(q, m).get(0), rows.get(0));
      }
  }

  @Test
  void branchesAndUnrequiredEdges() {
    var w = new SubStructSearchExhaustiveTreeWalker();
    var star = graph("CNCC", "0-1", "1-2", "1-3");
    assertEquals(6, embeddings(star, star).size());
    assertEquals(1, verify(w, star, star, false).size());
    assertTrue(verify(w, star, path("CNCC"), false).isEmpty());
    var ring = graph("COC", "0-1", "1-2", "2-0");
    // The third edge in the host is permitted.
    assertEquals(2, embeddings(path("COC"), ring).size());
    assertEquals(1, verify(w, path("COC"), ring, false).size());
    assertTrue(verify(w, ring, path("COCC"), false).isEmpty());
  }

  @Test
  void closureOrders() {
    var w = new SubStructSearchExhaustiveTreeWalker();
    var saturated = graph("OCC", "0-1", "1-2", "2-0");
    // Both candidate carbons have degree two. The required closing bond is absent.
    assertTrue(verify(w, saturated, path("CCOCC"), false).isEmpty());
    var substituted = graph("OCCCC", "0-1", "0-2", "1-2", "1-3", "2-4");
    assertEquals(1, verify(w, substituted, substituted, false).size());
    var unsaturated = graph("OCC", "0-1", "1=2", "2-0");
    for (var q : List.of(saturated, unsaturated))
      for (var m : List.of(saturated, unsaturated))
        assertEquals(q == m ? 1 : 0, verify(w, q, m, false).size());
    // Two triangles share the N-C bond. Each outer carbon closes one cycle.
    var bicyclic = graph("NCCC", "0-1", "0-2", "0-3", "1-2", "1-3");
    assertEquals(1, verify(w, bicyclic, bicyclic, false).size());
    assertTrue(
        verify(w, bicyclic, graph("NCCCC", "0-1", "0-2", "0-3", "1-2", "1-4"), false).isEmpty());
    assertEquals(1, verify(w, graph("CN", "0#1"), graph("CCN", "0-1", "1#2"), false).size());
    assertTrue(verify(w, graph("CN", "0#1"), graph("CCN", "0-1", "1=2"), false).isEmpty());
  }

  private static StereoMolecule smiles(String text, boolean query) throws Exception {
    var m = new SmilesParser().parseMolecule(text);
    m.setFragment(query);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    return m;
  }

  @Test
  void aromatic() {
    var w = new SubStructSearchExhaustiveTreeWalker();
    var m = graph("CCCCCC", "0=1", "1-2", "2=3", "3-4", "4=5", "5-0").build(false);
    var f = graph("CCCCCC", "0-1", "1=2", "2-3", "3=4", "4-5", "5=0").build(true);
    for (int i = 0; i < 6; i++) {
      assertTrue(f.isDelocalizedBond(i));
      assertTrue(m.isDelocalizedBond(i));
    }
    assertEquals(1, search(w, f, m));
    int[] row = w.getMatches().get(0);
    assertEquals(6, Arrays.stream(row).distinct().count());
    for (int i = 0; i < 6; i++)
      assertTrue(Set.of(1, 5).contains(Math.abs(row[i] - row[(i + 1) % 6])));
    var saturated = graph("CCCCCC", "0-1", "1-2", "2-3", "3-4", "4-5", "5-0");
    assertEquals(0, search(w, f, saturated.build(false)));
  }

  @Test
  void attachmentPoints() {
    var w = new SubStructSearchExhaustiveTreeWalker();
    assertEquals(3, verify(w, path("*"), path("CNO"), false).size());
    assertEquals(1, verify(w, path("C"), path("C*"), false).size());
    assertEquals(1, verify(w, path("*"), path("*"), false).size());
    assertEquals(1, verify(w, path("C*"), path("CN"), false).size());
    assertTrue(verify(w, path("CO"), path("C*"), false).isEmpty());
    assertTrue(verify(w, path("C*C"), path("CCN"), false).isEmpty());
  }

  @Test
  void queryFeatureScope() {
    var w = new SubStructSearchExhaustiveTreeWalker();
    var target = path("CO").build(false);
    var any = path("C").build(true);
    any.setAtomQueryFeature(0, Molecule.cAtomQFAny, true);
    any.ensureHelperArrays(Molecule.cHelperCIP);
    assertNotEquals(0, any.getAtomQueryFeatures(0) & Molecule.cAtomQFAny);
    // This walker uses atomic numbers, including zero for an attachment point.
    assertEquals(1, search(w, any, target));
    assertArrayEquals(new int[] {0}, w.getMatches().get(0));
    var list = path("C").build(true);
    list.setAtomList(0, new int[] {7, 8});
    list.ensureHelperArrays(Molecule.cHelperCIP);
    assertArrayEquals(new int[] {7, 8}, list.getAtomList(0));
    assertEquals(1, search(w, list, target));
    assertArrayEquals(new int[] {0}, w.getMatches().get(0));
    var exclusion = path("CO").build(true);
    exclusion.setAtomQueryFeature(1, Molecule.cAtomQFExcludeGroup, true);
    exclusion.ensureHelperArrays(Molecule.cHelperCIP);
    assertEquals(1, search(w, exclusion, path("CCO").build(false)));
    assertArrayEquals(new int[] {1, 2}, w.getMatches().get(0));
  }

  @Test
  void stereoScope() throws Exception {
    var w = new SubStructSearchExhaustiveTreeWalker();
    var left = smiles("F[C@](Cl)(Br)I", true);
    var right = smiles("F[C@@](Cl)(Br)I", false);
    assertNotEquals(left.getAtomParity(1), right.getAtomParity(1));
    assertNotEquals(left.getBondType(left.getBond(1, 3)), right.getBondType(right.getBond(1, 3)));
    assertEquals(1, search(w, left, smiles("F[C@](Cl)(Br)I", false)));
    assertEquals(0, search(w, left, right));
    var trans = smiles("F/C=C/F", true);
    var cis = smiles("F/C=C\\F", false);
    int a = trans.getBond(1, 2), b = cis.getBond(1, 2);
    assertEquals(Molecule.cBondParityEor1, trans.getBondParity(a));
    assertEquals(Molecule.cBondParityZor2, cis.getBondParity(b));
    assertEquals(trans.getBondType(a), cis.getBondType(b));
    assertEquals(1, search(w, trans, cis));
  }

  @Test
  void isotopeChargeAndHydrogenScope() throws Exception {
    var w = new SubStructSearchExhaustiveTreeWalker();
    var n = smiles("[NH4+]", false);
    assertEquals(1, n.getAtomCharge(0));
    assertEquals(1, search(w, smiles("N", true), n));
    var carbon = smiles("[13CH4]", false);
    assertEquals(13, carbon.getAtomMass(0));
    assertEquals(1, search(w, path("C").build(true), carbon));
    var d = smiles("[2H]O", true);
    var hydrogen = smiles("[H]O", true);
    assertEquals(2, d.getAtoms());
    assertEquals(1, hydrogen.getAtoms());
    assertEquals(1, search(w, d, smiles("[2H]O", false)));
    assertEquals(2, w.getMatches().get(0).length);
    assertEquals(1, search(w, hydrogen, smiles("O", false)));
    assertEquals(1, w.getMatches().get(0).length);
  }

  @Test
  void separatedControl() {
    var w = new SubStructSearchExhaustiveTreeWalker();
    var target = graph("CCNCCN", "0-1", "1-2", "3-4", "4-5");
    var query = path("NCC");
    var rows = verify(w, query, target, false);
    assertEquals(2, rows.size());
    assertArrayEquals(new int[] {5, 4, 3}, rows.get(0));
    assertArrayEquals(new int[] {2, 1, 0}, rows.get(1));
    assertEquals(2, w.findFragmentInMolecule());
    assertNotSame(rows, w.getMatches());
    for (int i = 0; i < 2; i++) assertArrayEquals(rows.get(i), w.getMatches().get(i));
    assertTrue(verify(w, path("NOC"), target, false).isEmpty());
    assertEquals(2, rows.size());
  }

  // Exhaust every labelled simple graph up to the size limit, degree at most three.
  // This is a topology panel, without assumptions about stable three-dimensional structures.
  private record Input(Graph graph, StereoMolecule molecule, int bonds, boolean connected) {}

  private static List<Input> graphs(int limit, boolean query) {
    List<Input> out = new ArrayList<>();
    for (int n = 1; n <= limit; n++) {
      next:
      for (int mask = 0; mask < 1 << (n * (n - 1) / 2); mask++) {
        var g = graph("C".repeat(n));
        int k = 0;
        int[] degree = new int[n];
        for (int i = 1; i < n; i++)
          for (int j = 0; j < i; j++)
            if ((mask & (1 << k++)) != 0) {
              if (++degree[i] > 3 || ++degree[j] > 3) continue next;
              g.edges[i][j] = g.edges[j][i] = 1;
            }
        var reached = new BitSet();
        reached.set(0);
        for (int pass = 1; pass < n; pass++)
          for (int i = 0; i < n; i++)
            if (reached.get(i)) for (int j = 0; j < n; j++) if (g.edges[i][j] != 0) reached.set(j);
        out.add(new Input(g, g.build(query), Integer.bitCount(mask), reached.cardinality() == n));
      }
    }
    return out;
  }

  private static void exhaustiveRoots(SubStructSearchExhaustiveTreeWalker w) {
    var queries = graphs(4, true);
    var targets = graphs(5, false);
    assertEquals(75, queries.size());
    assertEquals(843, targets.size());
    int traversals = 0;
    boolean anyOverlap = false;
    for (var m : targets)
      for (var q : queries) {
        if (!q.connected || q.graph.size() > m.graph.size() || q.bonds > m.bonds) continue;
        var all = embeddings(q.graph, m.graph);
        int n = search(w, q.molecule, m.molecule);
        assertEquals(all.isEmpty(), n == 0);
        anyOverlap |= checkRows(all, w.getMatches(), n);
        traversals++;
      }
    assertEquals(28694, traversals);
    assertEquals(PIN, anyOverlap);
  }

  @Test
  void matchedRoots() {
    var w = new SubStructSearchExhaustiveTreeWalker();
    exhaustiveRoots(w);
    for (int n = 3; n <= 9; n++) {
      var rows = verify(w, path("CC"), path("C".repeat(n)), PIN);
      assertEquals(PIN ? n - 1 : n / 2, rows.size());
      for (int i = 0; i < rows.size(); i++) {
        int end = n - 1 - (PIN ? i : 2 * i);
        assertArrayEquals(new int[] {end, end - 1}, rows.get(i));
      }
    }
    var ring = graph("CCCC", "0-1", "1-2", "2-3", "3-0");
    assertEquals(PIN ? 3 : 2, verify(w, path("CC"), ring, PIN).size());
    assertEquals(PIN ? 2 : 1, verify(w, path("NCCN"), path("NCCNCCN"), PIN).size());
    assertEquals(
        PIN ? 2 : 1, verify(w, path("CC"), graph("CCCC", "0-1", "1-2", "1-3"), PIN).size());
  }

  @Test
  void capacity() {
    var w = new SubStructSearchExhaustiveTreeWalker();
    assertFalse(w.isMaxCapacityMatchListContainerReached());
    // Disconnected target atoms avoid confounding graph connectivity with the cap.
    for (int n : new int[] {63, 64, 65, 256, 64, 1}) {
      var target = graph("C".repeat(n)).build(false);
      int expected = Math.min(64, n);
      assertEquals(expected, search(w, path("C").build(true), target));
      assertEquals(n > 64, w.isMaxCapacityMatchListContainerReached());
      assertEquals(expected, w.getMatches().size());
      for (int i = 0; i < expected; i++)
        assertArrayEquals(new int[] {n - 1 - i}, w.getMatches().get(i));
    }
  }

  @Test
  void rejectedSearch() {
    for (boolean tooManyAtoms : new boolean[] {false, true}) {
      var w = new SubStructSearchExhaustiveTreeWalker();
      var q = path("C").build(true);
      assertEquals(64, search(w, q, graph("C".repeat(65)).build(false)));
      var previous = w.getMatches();
      assertTrue(w.isMaxCapacityMatchListContainerReached());
      var f = (tooManyAtoms ? path("CCC") : path("CC")).build(true);
      assertEquals(0, search(w, f, graph("CC").build(false)));
      assertEquals(PIN, w.isMaxCapacityMatchListContainerReached());
      assertEquals(PIN ? 64 : 0, w.getMatches().size());
      assertEquals(64, previous.size());
      var fresh = new SubStructSearchExhaustiveTreeWalker();
      assertEquals(0, search(fresh, f, graph("CC").build(false)));
      if (PIN) assertNull(fresh.getMatches());
      else assertTrue(fresh.getMatches().isEmpty());
      assertEquals(1, search(w, q, path("C").build(false)));
      assertFalse(w.isMaxCapacityMatchListContainerReached());
    }
  }

  @Test
  void emptyTarget() {
    var w = new SubStructSearchExhaustiveTreeWalker();
    assertEquals(0, search(w, path("C").build(true), graph("").build(false)));
    assertFalse(w.isMaxCapacityMatchListContainerReached());
    assertEquals(1, search(w, path("C").build(true), path("C").build(false)));
  }

  @Test
  void emptyFragment() {
    var w = new SubStructSearchExhaustiveTreeWalker();
    for (var m : List.of(path("CO").build(false), graph("").build(false))) {
      w.setFragment(graph("").build(true));
      w.setMolecule(m);
      if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, w::findFragmentInMolecule);
      else {
        assertEquals(0, w.findFragmentInMolecule());
        assertTrue(w.getMatches().isEmpty());
        assertFalse(w.isMaxCapacityMatchListContainerReached());
      }
      assertEquals(1, search(w, path("C").build(true), path("C").build(false)));
    }
  }

  @Test
  void disconnectedQuery() {
    var w = new SubStructSearchExhaustiveTreeWalker();
    var query = graph("CO").build(true);
    for (var target : List.of(path("CCO"), graph("CO"), path("CCC"))) {
      w.setFragment(query);
      w.setMolecule(target.build(false));
      if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, w::findFragmentInMolecule);
      else {
        var e = assertThrows(IllegalArgumentException.class, w::findFragmentInMolecule);
        assertTrue(e.getMessage().contains("connected"));
      }
      assertEquals(1, search(w, path("O").build(true), path("CO").build(false)));
    }
    assertEquals(0, search(w, query, path("C").build(false)));
  }
}
