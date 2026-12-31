import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.reaction.OverlapResultAccess;
import com.actelion.research.chem.reaction.Reaction;
import java.util.*;
import org.junit.jupiter.api.Test;

class ReactionOverlapTest {
  private static StereoMolecule chain(String atoms) {
    var m = new StereoMolecule();
    for (int i = 0; i < atoms.length(); i++) {
      m.addAtom(
          switch (atoms.charAt(i)) {
            case 'C' -> 6;
            case 'N' -> 7;
            case 'O' -> 8;
            default -> throw new IllegalArgumentException(atoms);
          });
      if (i > 0) m.addBond(i - 1, i, Molecule.cBondTypeSingle);
    }
    m.ensureHelperArrays(Molecule.cHelperSymmetrySimple);
    return m;
  }

  private static String reverse(String s) {
    return new StringBuilder(s).reverse().toString();
  }

  private static String key(String s) {
    String other = reverse(s);
    return s.compareTo(other) < 0 ? s : other;
  }

  // Every connected subgraph with a bond in an unbranched chain is a contiguous window.
  private static Set<String> windows(String s) {
    Set<String> paths = new HashSet<>();
    for (int i = 0; i < s.length(); i++)
      for (int j = i + 2; j <= s.length(); j++) paths.add(key(s.substring(i, j)));
    return paths;
  }

  private record Match(int reactant, int product, String path) {}

  private static Set<Match> largest(List<String> left, List<String> right) {
    Set<Match> all = new HashSet<>();
    for (int i = 0; i < left.size(); i++)
      for (int j = 0; j < right.size(); j++) {
        var common = windows(left.get(i));
        common.retainAll(windows(right.get(j)));
        for (String word : common) all.add(new Match(i, j, word));
      }
    int size = all.stream().mapToInt(m -> m.path.length()).max().orElse(0);
    all.removeIf(m -> m.path.length() < size);
    return all;
  }

  private static String readPath(StereoMolecule m) {
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    int n = m.getAllAtoms();
    assertTrue(n >= 2);
    assertEquals(n - 1, m.getAllBonds());
    for (int b = 0; b < n - 1; b++) assertEquals(Molecule.cBondTypeSingle, m.getBondType(b));
    int end = -1;
    int ends = 0;
    for (int i = 0; i < n; i++) {
      assertEquals(0, m.getAtomCharge(i));
      if (m.getConnAtoms(i) == 1) {
        end = i;
        ends++;
      } else assertEquals(2, m.getConnAtoms(i));
    }
    assertEquals(2, ends);
    boolean[] seen = new boolean[n];
    var s = new StringBuilder();
    while (end != -1) {
      assertFalse(seen[end]);
      seen[end] = true;
      s.append(
          switch (m.getAtomicNo(end)) {
            case 6 -> 'C';
            case 7 -> 'N';
            case 8 -> 'O';
            default -> throw new AssertionError();
          });
      int next = -1;
      for (int j = 0; j < m.getConnAtoms(end); j++) {
        int neighbour = m.getConnAtom(end, j);
        if (!seen[neighbour]) next = neighbour;
      }
      end = next;
    }
    assertEquals(n, s.length());
    return key(s.toString());
  }

  private static Match check(List<String> left, List<String> right) {
    var expected = largest(left, right);
    var reaction = new Reaction();
    for (String s : left) reaction.addReactant(chain(s));
    for (String s : right) reaction.addProduct(chain(s));
    var winner = OverlapResultAccess.find(reaction);
    if (expected.isEmpty()) {
      assertNull(winner);
      return null;
    }
    assertNotNull(winner);
    var actual = new Match(winner.reactant(), winner.product(), readPath(winner.molecule()));
    assertTrue(expected.contains(actual), () -> actual + " outside " + expected);
    return actual;
  }

  @Test
  void participantOrder() {
    for (String r : List.of("CCCO", "OCCC"))
      for (String p : List.of("CCCOC", "COCCC"))
        for (int i = 0; i < 2; i++)
          for (int j = 0; j < 2; j++) {
            var left = i == 0 ? List.of(r, "CC") : List.of("CC", r);
            var right = j == 0 ? List.of(p, "CCN") : List.of("CCN", p);
            assertEquals(new Match(i, j, "CCCO"), check(left, right));
          }
  }

  @Test
  void internalWindows() {
    // Both chains extend beyond the match. Neither whole chain is an answer.
    for (String a : List.of("NCCCON", "NOCCCN"))
      for (String b : List.of("OCCCOC", "COCCCO"))
        for (boolean swap : List.of(true, false))
          assertEquals(
              new Match(0, 0, "CCCO"), check(List.of(swap ? b : a), List.of(swap ? a : b)));
  }

  @Test
  void tiesAndEmptySides() {
    assertNull(check(List.of("CCO"), List.of()));
    assertNull(check(List.of(), List.of("CCO")));
    assertNull(check(List.of("CO"), List.of("NN")));
    // Both cross-pairs win scientifically. Java keeps the first reactant encountered.
    for (String a : List.of("CCN", "CCO")) {
      String b = a.equals("CCN") ? "CCO" : "CCN";
      assertEquals(new Match(0, 1, a), check(List.of(a, b), List.of(b, a)));
    }
    assertEquals(new Match(0, 0, "CCO"), check(List.of("CCO"), List.of("CCOC", "OCCC")));
  }

  @Test
  void mutableResult() {
    var original = chain("CCO");
    var replacement = chain("CN");
    var row = new OverlapResultAccess(original, 1, 2);
    assertSame(original, row.molecule());
    assertEquals("MCS Result: R=1 P=2 #Atoms=3", row.toString());
    row.product(4);
    assertEquals(1, row.reactant());
    assertEquals(4, row.product());
    row.reactant(3);
    assertEquals(3, row.reactant());
    assertEquals(4, row.product());
    assertSame(original, row.molecule());
    row.molecule(replacement);
    assertSame(replacement, row.molecule());
    assertEquals("MCS Result: R=3 P=4 #Atoms=2", row.toString());
    replacement.addAtom(8);
    assertEquals("MCS Result: R=3 P=4 #Atoms=3", row.toString());
    assertEquals("CCO", readPath(original));
  }
}
