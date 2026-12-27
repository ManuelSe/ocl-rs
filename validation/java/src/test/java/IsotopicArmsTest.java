import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class IsotopicArmsTest {
  private static final int R = cAtomCIPParityRorM, S = cAtomCIPParitySorP;
  private static final int[][] V = {{1, 1, 1}, {-1, 1, -1}, {-1, -1, 1}, {1, -1, -1}};
  private static final int[] IDENTITY = {0, 1, 2, 3, 4, 5, 6, 7, 8};

  // Two explicit isotope sites and an implicit H. For T,D at the two sites
  // the left tetrahedron has negative determinant and the right positive.
  private record Arm(int carbon, int first, int second, int ref) {
    static Arm from(int bits, int ref) {
      return new Arm(12 + (bits & 1), 2 + ((bits >> 1) & 1), 2 + ((bits >> 2) & 1), ref);
    }

    int hand() {
      return first == second ? cAtomCIPParityNone : first > second ? ref : opposite(ref);
    }

    // Increasing order: DD, DT(S), DT(R), TT within each carbon isotope.
    int priority() {
      int local = first == second ? (first == 2 ? 0 : 3) : (hand() == R ? 2 : 1);
      return 4 * (carbon - 12) + local;
    }

    String smiles(boolean swap) {
      // Inward carbon, then D before T is an odd exchange from C,T,D,H.
      // The bracket H can be placed last by two exchanges.
      boolean lowFirst = swap ? second < first : first < second;
      String marker = first == second ? "" : (hand() == R) == lowFirst ? "@" : "@@";
      return "["
          + carbon
          + "C"
          + marker
          + "H](["
          + (swap ? second : first)
          + "H])["
          + (swap ? first : second)
          + "H]";
    }
  }

  private static int opposite(int label) {
    return label == R ? S : R;
  }

  private record State(Arm left, Arm right, boolean mirror) {
    static State from(int mask, boolean mirror) {
      return new State(Arm.from(mask, mirror ? S : R), Arm.from(mask >> 3, mirror ? R : S), mirror);
    }

    int center() {
      // The signed volume of Br, Cl, left relative to right is positive (S).
      int l = left.priority(), r = right.priority();
      return l == r ? cAtomCIPParityNone : (l > r) != mirror ? S : R;
    }

    int chirality() {
      if (center() == 0 && left.hand() == 0) return cChiralityNotChiral;
      if (left.carbon == right.carbon && left.hand() != 0 && right.hand() == opposite(left.hand()))
        return cChiralityMeso;
      return cChiralityKnownEnantiomer;
    }

    int key() {
      // Restore the reference orientation by exchanging the two arms.
      return mirror
          ? 8 * right.priority() + left.priority()
          : 8 * left.priority() + right.priority();
    }
  }

  private static void add(
      StereoMolecule m, int parent, int element, int mass, int dir, double scale, boolean mirror) {
    int a = m.addAtom(element);
    m.setAtomMass(a, mass);
    Coordinates p = m.getAtomCoordinates(parent);
    m.setAtomX(a, p.x + (mirror ? -scale : scale) * V[dir][0]);
    m.setAtomY(a, p.y + scale * V[dir][1]);
    m.setAtomZ(a, p.z + scale * V[dir][2]);
    m.addBond(parent, a, cBondTypeSingle);
  }

  private static StereoMolecule geometry(State s) {
    var m = new StereoMolecule();
    m.addAtom(6);
    add(m, 0, 35, 0, 0, 1.1, s.mirror);
    add(m, 0, 17, 0, 1, 1.0, s.mirror);
    add(m, 0, 6, s.left.carbon, 2, 0.9, s.mirror);
    add(m, 0, 6, s.right.carbon, 3, 0.9, s.mirror);
    add(m, 3, 1, s.left.first, 0, -0.6, s.mirror);
    add(m, 3, 1, s.left.second, 1, -0.6, s.mirror);
    add(m, 4, 1, s.right.first, 0, -0.6, s.mirror);
    add(m, 4, 1, s.right.second, 1, -0.6, s.mirror);
    return m;
  }

  private static void site(StereoMolecule m, int c, int h1, int h2, Arm expected) {
    assertEquals(6, m.getAtomicNo(c));
    assertEquals(expected.carbon, m.getAtomMass(c));
    assertEquals(expected.first, m.getAtomMass(h1));
    assertEquals(expected.second, m.getAtomMass(h2));
    for (int h : new int[] {h1, h2}) {
      assertEquals(1, m.getAtomicNo(h));
      assertEquals(c, m.getConnAtom(h, 0));
    }
    assertEquals(1, m.getImplicitHydrogens(c));
    assertEquals(expected.hand(), m.getAtomCIPParity(c));
    assertEquals(expected.hand() != 0, m.isAtomStereoCenter(c));
  }

  private static String check(StereoMolecule m, State s, int[] map) {
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(9, m.getAllAtoms());
    site(m, map[3], map[5], map[6], s.left);
    site(m, map[4], map[7], map[8], s.right);
    int c = map[0];
    assertEquals(35, m.getAtomicNo(map[1]));
    assertEquals(17, m.getAtomicNo(map[2]));
    for (int i = 1; i <= 4; i++) assertTrue(m.getBond(c, map[i]) >= 0);
    assertEquals(s.center(), m.getAtomCIPParity(c), s::toString);
    assertEquals(s.center() != 0, m.isAtomStereoCenter(c));
    assertEquals(s.center() == 0, m.getAtomParity(c) == cAtomParityNone);
    assertEquals(s.chirality(), m.getChirality() & ~cChiralityIsomerCountMask, s::toString);
    assertFalse(m.getCanonizer().hasCIPParityDistinctionProblem());
    return m.getIDCode();
  }

  @Test
  void isotopePartitionAndReflection() {
    Map<Integer, String> classes = new HashMap<>();
    int meso = 0, achiral = 0;
    for (int mask = 0; mask < 64; mask++) {
      State a = State.from(mask, false), b = State.from(mask, true);
      String[] ids = new String[2];
      for (var s : List.of(a, b)) {
        var m = geometry(s);
        String id = check(m, s, IDENTITY);
        ids[s.mirror ? 1 : 0] = id;
        var restored = new IDCodeParser().getCompactMolecule(id);
        assertEquals(id, check(restored, s, m.getCanonizer().getGraphIndexes()));
        classes.putIfAbsent(s.key(), id);
        assertEquals(classes.get(s.key()), id);
      }
      assertEquals(a.chirality() != cChiralityKnownEnantiomer, ids[0].equals(ids[1]));
      if (a.chirality() == cChiralityMeso) meso++;
      if (a.chirality() == cChiralityNotChiral) achiral++;
    }
    assertEquals(64, classes.size());
    assertEquals(64, new HashSet<>(classes.values()).size());
    assertEquals(4, meso);
    assertEquals(4, achiral);
  }

  @Test
  void smilesHydrogenOrder() {
    for (int mask = 0; mask < 64; mask++)
      for (boolean mirror : new boolean[] {false, true}) {
        var s = State.from(mask, mirror);
        String id = check(geometry(s), s, IDENTITY);
        for (int swap = 0; swap < 4; swap++) {
          boolean a = (swap & 1) != 0, b = (swap & 2) != 0;
          String input =
              "Br"
                  + (s.center() == 0 ? "C" : mirror ? "[C@@]" : "[C@]")
                  + "(Cl)("
                  + s.left.smiles(a)
                  + ")"
                  + s.right.smiles(b);
          var p = new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES);
          p.setRandomSeed(42);
          StereoMolecule parsed = p.parseMolecule(input);
          assertNotNull(parsed, input);
          int[] order = {1, 0, 2, 3, 6, a ? 5 : 4, a ? 4 : 5, b ? 8 : 7, b ? 7 : 8};
          assertEquals(id, check(parsed, s, order), input);
        }
      }
  }

  @Test
  void allSingleMassEdits() {
    int[] sites = {3, 5, 6, 4, 7, 8};
    for (int mask = 0; mask < 64; mask++) {
      var s = State.from(mask, false);
      var m = geometry(s);
      String original = check(m, s, IDENTITY);
      for (int bit = 0; bit < 6; bit++) {
        int atom = sites[bit];
        int before = m.getAtomMass(atom);
        var next = State.from(mask ^ (1 << bit), false);
        // Toggle 12/13 or 2/3 at this site only.
        m.setAtomMass(atom, before ^ 1);
        m.ensureHelperArrays(cHelperAll);
        assertEquals(check(geometry(next), next, IDENTITY), check(m, next, IDENTITY));
        m.setAtomMass(atom, before);
        assertEquals(original, check(m, s, IDENTITY));
      }
    }
  }

  private static void place(StereoMolecule m, int atom, Coordinates c) {
    m.setAtomX(atom, c.x);
    m.setAtomY(atom, c.y);
    m.setAtomZ(atom, c.z);
  }

  @Test
  void exchangeHydrogenPositionsAndCompensateWithMass() {
    int different = 0;
    for (int mask = 0; mask < 64; mask++)
      for (int a : new int[] {5, 7}) {
        var s = State.from(mask, false);
        var m = geometry(s);
        String id = check(m, s, IDENTITY);
        int b = a + 1;
        int first = m.getAtomMass(a), second = m.getAtomMass(b);
        int[] exchange = IDENTITY.clone();
        exchange[a] = b;
        exchange[b] = a;
        var save = new Coordinates(m.getAtomCoordinates(a));
        place(m, a, m.getAtomCoordinates(b));
        place(m, b, save);
        // Swapping unequal positions is equivalent to changing both mass bits.
        int bits = a == 5 ? 0b000110 : 0b110000;
        var next = first == second ? s : State.from(mask ^ bits, false);
        String changed = check(m, next, exchange);
        assertEquals(first == second, id.equals(changed));
        if (!id.equals(changed)) different++;
        m.setAtomMass(a, second);
        m.setAtomMass(b, first);
        assertEquals(id, check(m, s, exchange));
      }
    assertEquals(64, different);
  }

  @Test
  void reindexNeighboursAndReverseBonds() {
    for (int mask = 0; mask < 64; mask++) {
      var s = State.from(mask, false);
      String original = check(geometry(s), s, IDENTITY);
      int permutations = 0;
      for (int i = 1; i <= 4; i++)
        for (int j = 2; j <= 4; j++)
          for (int k = 3; k <= 4; k++) {
            var m = geometry(s);
            int[] map = IDENTITY.clone();
            int first = 1;
            for (int index : new int[] {i, j, k}) {
              if (index != first) {
                m.swapAtoms(first, index);
                for (int a = 0; a < map.length; a++)
                  if (map[a] == first) map[a] = index;
                  else if (map[a] == index) map[a] = first;
              }
              first++;
            }
            for (int b = 0; b < 4; b++) m.swapBonds(b, 7 - b);
            assertEquals(original, check(m, s, map));
            permutations++;
          }
      assertEquals(24, permutations);
    }
  }
}
