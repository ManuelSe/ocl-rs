import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.mcs.MCS;
import java.util.*;
import org.junit.jupiter.api.Test;

class McsGrowthTest {
  private static final boolean PIN = true;

  private static StereoMolecule chain(String word) {
    var m = new StereoMolecule();
    for (int i = 0; i < word.length(); i++) {
      m.addAtom(word.charAt(i) == 'C' ? 6 : 7);
      if (i > 0) m.addBond(i - 1, i, Molecule.cBondTypeSingle);
    }
    m.ensureHelperArrays(Molecule.cHelperRings);
    return m;
  }

  // Pentan-3-amine. Bonds 0..3 form the five-carbon path, bond 4 leads to N.
  private static StereoMolecule branched(int rank, boolean reorder) {
    var f = new StereoMolecule();
    for (int i = 0; i < 6; i++) f.addAtom(i == 5 ? 7 : 6);
    var pending = new ArrayList<>(List.of(0, 1, 2, 3, 4));
    while (!pending.isEmpty()) {
      int size = pending.size();
      int b = pending.remove(rank % size);
      rank /= size;
      f.addBond(b == 4 ? 2 : b, b + 1, Molecule.cBondTypeSingle);
    }
    if (reorder) f.swapAtoms(2, 5);
    f.ensureHelperArrays(Molecule.cHelperRings);
    return f;
  }

  // Each maximal path in this experiment has at most one nitrogen, at its end.
  private static String path(StereoMolecule m) {
    int n = 0;
    assertEquals(m.getBonds() + 1, m.getAtoms());
    for (int a = 0; a < m.getAtoms(); a++) {
      assertTrue(m.getConnAtoms(a) == 1 || m.getConnAtoms(a) == 2);
      if (m.getAtomicNo(a) == 7) {
        assertEquals(1, m.getConnAtoms(a));
        n++;
      } else assertEquals(6, m.getAtomicNo(a));
    }
    assertTrue(n <= 1);
    return "C".repeat(m.getAtoms() - n) + "N".repeat(n);
  }

  private static Set<String> alternatives(MCS c) {
    var result = new TreeSet<String>();
    for (var m : c.getAllCommonSubstructures()) result.add(path(m));
    return result;
  }

  @Test
  void branchOrder() {
    var c = new MCS();
    for (String target : List.of("CCCCCN", "NCCCCC"))
      for (boolean reorder : List.of(true, false)) {
        var m = chain(target);
        int shorter = 0;
        for (int order = 0; order < 120; order++) {
          var f = branched(order, reorder);
          c.set(m, f);
          if (order % 2 == 1) assertNotNull(c.getMCSBondArray(null, null));
          var common = c.getMCS();
          var masks = c.getMCSBondArray(null, null);
          int length = common.getBonds();
          if (length == 3) {
            shorter++;
            assertEquals("CCCN", path(common));
          } else {
            assertEquals(4, length);
            assertEquals("CCCCC", path(common));
          }
          assertEquals((double) length / 5, c.getScore());
          int[] map = c.getArrMatchListFrag2Mol();
          int selected = 0;
          boolean[] mapped = new boolean[5];
          for (int b = 0; b < 5; b++)
            if (masks[1][b]) {
              selected++;
              int a = f.getBondAtom(0, b), d = f.getBondAtom(1, b);
              assertEquals(f.getAtomicNo(a), m.getAtomicNo(map[a]));
              assertEquals(f.getAtomicNo(d), m.getAtomicNo(map[d]));
              mapped[m.getBond(map[a], map[d])] = true;
            }
          assertEquals(length, selected);
          assertArrayEquals(mapped, masks[0]);
          var hits = alternatives(c);
          if (length == 3) assertEquals(Set.of("CCCN"), hits);
          else if (!PIN) assertEquals(Set.of("CCCN", "CCCCC"), hits);
          assertEquals(length, c.getMCS().getBonds());
        }
        assertEquals(PIN ? 24 : 0, shorter);
      }
  }

  @Test
  void equalMaxima() {
    var c = new MCS();
    c.set(chain("CCCCNN"), branched(0, false));
    var expected = PIN ? Set.of("CCCN") : Set.of("CCCN", "CCCC");
    assertEquals(expected, alternatives(c));
    assertEquals(3, c.getMCS().getBonds());
    assertEquals(expected, alternatives(c));
  }

  @Test
  void fullAndDisjoint() {
    var c = new MCS();
    for (int i = 0; i < 120; i++) {
      var f = branched(i, false);
      c.set(branched(119 - i, true), f);
      assertEquals(5, c.getMCS().getBonds());
      assertEquals(1, c.getScore());
      c.set(chain("NNNNNN"), f);
      assertNull(c.getMCS());
      assertNull(c.getAllCommonSubstructures());
      c.set(chain("CCCCCC"), f);
      assertEquals("CCCCC", path(c.getMCS()));
      assertEquals(Set.of("CCCCC"), alternatives(c));
    }
  }

  @Test
  void blockedNitrogen() {
    var c = new MCS();
    var m = chain("CCCCCN");
    boolean[] excluded = {false, false, false, false, false, true};
    for (int i = 0; i < 120; i++) {
      c.set(m, branched(i, false), excluded);
      assertEquals("CCCCC", path(c.getMCS()));
      var masks = c.getMCSBondArray(null, null);
      assertArrayEquals(new boolean[] {true, true, true, true, false}, masks[0]);
      assertEquals(Set.of("CCCCC"), alternatives(c));
    }
  }
}
