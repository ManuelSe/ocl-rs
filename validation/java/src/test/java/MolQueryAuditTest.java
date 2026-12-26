import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class MolQueryAuditTest {
  private static final boolean PIN = true;
  private static final int[] ELEMENT = {6, 7, 8, 9, 17};
  private static final String[] LABEL = {"C", "N", "O", "F", "Cl"};
  private static final int[] HELPERS = {cHelperNone, cHelperNeighbours, cHelperRings,
      cHelperParities, cHelperCIP, cHelperSymmetrySimple, cHelperSymmetryStereoHeterotopicity};

  private static StereoMolecule read(String text, int level) {
    var m = new StereoMolecule();
    assertTrue(new MolfileParser().parse(m, text));
    assertEquals(1, m.getAllAtoms());
    assertEquals(41, m.getAtomMapNo(0));
    // An unconstrained C is also a valid substructure query.
    if (!m.isFragment()) m.setFragment(true);
    if (level != cHelperNone) m.ensureHelperArrays(level);
    return m;
  }

  private static String v2(String atom, String property) {
    return "query\n  OCL-RS\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n"
        + "    0.0000    0.0000    0.0000 " + atom + "   0  0  0  0  0  0  0  0  0 41  0  0\n"
        + property + "\nM  END\n";
  }

  private static String v3(String atom, String property) {
    return "query\n  OCL-RS\n\n  0  0  0  0  0  0              0 V3000\n"
        + "M  V30 BEGIN CTAB\nM  V30 COUNTS 1 0 0 0 0\nM  V30 BEGIN ATOM\n"
        + "M  V30 1 " + atom + " 0 0 0 41" + property
        + "\nM  V30 END ATOM\nM  V30 END CTAB\nM  END\n";
  }

  private static StereoMolecule roundTrip(StereoMolecule m, boolean v3) {
    String text = v3 ? new MolfileV3Creator(m, false).getMolfile()
        : new MolfileCreator(m, false).getMolfile();
    return read(text, cHelperCIP);
  }

  private static boolean matches(StereoMolecule query, StereoMolecule target) {
    var search = new SSSearcher();
    search.setMol(query, target);
    return search.isFragmentInMolecule();
  }

  private static StereoMolecule ring(boolean v3, int count, int level) {
    return read(v3 ? v3("C", " RBCNT=" + count)
        : v2("C", "M  RBC  1   1  " + (count < 0 ? "" : " ") + count), level);
  }

  private static long flags(int count) {
    return switch (count) {
      case -1 -> cAtomQFNot2RingBonds | cAtomQFNot3RingBonds | cAtomQFNot4RingBonds;
      case 0 -> 0;
      case 1 -> cAtomQFNotChain;
      case 2 -> cAtomQFNotChain | cAtomQFNot3RingBonds | cAtomQFNot4RingBonds;
      case 3 -> cAtomQFNotChain | cAtomQFNot2RingBonds | cAtomQFNot4RingBonds;
      case 4 -> cAtomQFNotChain | cAtomQFNot2RingBonds | cAtomQFNot3RingBonds;
      default -> throw new AssertionError();
    };
  }

  // A ring edge has an alternate path between its endpoints when cut.
  private static boolean alternate(int[] adjacency, int from, int to) {
    int seen = 1 << from, prior;
    do {
      prior = seen;
      for (int i = 0; i < adjacency.length; i++) {
        if ((prior & 1 << i) == 0) continue;
        seen |= i == from ? adjacency[i] & ~(1 << to) : adjacency[i];
      }
    } while (prior != seen);
    return (seen & 1 << to) != 0;
  }

  private static void compareSites(StereoMolecule query, int count) {
    assertEquals(flags(count), query.getAtomQueryFeatures(0) & cAtomQFRingState);
    for (int code = 0; code < 1024; code++) {
      var target = new StereoMolecule();
      int[] adjacency = new int[5];
      for (int i = 0; i < 5; i++) target.addAtom(6);
      int bit = 1;
      for (int i = 0; i < 5; i++) {
        for (int j = 0; j < i; j++, bit <<= 1) {
          if ((code & bit) == 0) continue;
          adjacency[i] |= 1 << j;
          adjacency[j] |= 1 << i;
          target.addBond(i, j, cBondTypeSingle);
        }
      }
      int expected = 0;
      for (int i = 0; i < 5; i++) {
        int degree = 0;
        for (int j = 0; j < 5; j++) {
          if ((adjacency[i] & 1 << j) != 0 && alternate(adjacency, i, j)) degree++;
        }
        boolean accept = switch (count) {
          case -1 -> degree == 0;
          case 0 -> true;
          case 1 -> degree != 0;
          default -> degree == count;
        };
        if (accept) expected |= 1 << i;
      }
      var search = new SSSearcher();
      search.setMol(query, target);
      int found = search.findFragmentInMolecule(SSSearcher.cCountModeRigorous, SSSearcher.cDefaultMatchMode);
      assertEquals(Integer.bitCount(expected), found);
      int actual = 0;
      if (found > 0) for (int[] match : search.getMatchList()) actual |= 1 << match[0];
      assertEquals(expected, actual);
    }
  }

  @Test void threeRingBonds() {
    for (boolean v3 : new boolean[]{false, true}) {
      int actual = PIN ? -1 : 3;
      compareSites(ring(v3, 3, cHelperCIP), actual);
      for (int helper : HELPERS) {
        var m = ring(v3, 3, helper);
        assertEquals(PIN, matches(m, new SmilesParser().parseMolecule("CC")));
        assertEquals(!PIN, matches(m, new SmilesParser().parseMolecule("C1CC2CCC1C2")));
      }
      var direct = new StereoMolecule();
      direct.addAtom(6);
      direct.setAtomMapNo(0, 41, false);
      direct.setAtomQueryFeature(0, flags(3), true);
      compareSites(direct, 3);
      compareSites(roundTrip(direct, v3), actual);
    }
  }

  @Test void ringControls() {
    for (boolean v3 : new boolean[]{false, true}) {
      for (int n : new int[]{-1, 0, 1, 2, 4}) {
        var m = ring(v3, n, cHelperCIP);
        compareSites(m, n);
        // The V3000 writer explicitly approximates "any ring" with two ring bonds.
        compareSites(roundTrip(m, v3), n == 1 && v3 ? 2 : n);
      }
    }
  }

  private static StereoMolecule list(boolean v3, boolean exclude, int[] indices, int level) {
    StringJoiner v3Items = new StringJoiner(",");
    StringBuilder v2Items = new StringBuilder();
    for (int i : indices) {
      v3Items.add(LABEL[i]);
      v2Items.append(LABEL[i]).append(" ".repeat(4 - LABEL[i].length()));
    }
    return read(v3 ? v3((exclude ? "NOT[" : "[") + v3Items + "]", "")
        : v2("L", "M  ALS   1  " + indices.length + (exclude ? " T " : " F ") + v2Items), level);
  }

  private static int[] members(int mask) {
    return java.util.stream.IntStream.range(0, 5).filter(i -> (mask & 1 << i) != 0).toArray();
  }

  private static void elements(StereoMolecule m, int mask, boolean exclude) {
    assertEquals(exclude, (m.getAtomQueryFeatures(0) & cAtomQFAny) != 0);
    for (int i = 0; i < 5; i++) {
      var target = new StereoMolecule();
      target.addAtom(ELEMENT[i]);
      assertEquals(exclude ^ ((mask & 1 << i) != 0), matches(m, target));
    }
  }

  @Test void listControl() {
    for (boolean v3 : new boolean[]{false, true}) {
      var queries = new ArrayList<StereoMolecule>();
      var sets = new ArrayList<Integer>();
      for (int mask = 1; mask < 32; mask++) {
        for (boolean exclude : new boolean[]{false, true}) {
          if (!exclude && Integer.bitCount(mask) == 1) continue;
          var q = list(v3, exclude, members(mask), cHelperCIP);
          queries.add(q);
          // Complements include elements outside the sample alphabet as well.
          sets.add(exclude ? ~mask : mask);
          elements(q, mask, exclude);
          for (boolean writer : new boolean[]{false, true}) {
            var copy = roundTrip(q, writer);
            assertArrayEquals(q.getAtomList(0), copy.getAtomList(0));
            elements(copy, mask, exclude);
          }
        }
      }
      assertEquals(57, queries.size());
      for (int q = 0; q < queries.size(); q++)
        for (int t = 0; t < queries.size(); t++)
          assertEquals((sets.get(t) & ~sets.get(q)) == 0, matches(queries.get(q), queries.get(t)));
    }
  }

  @Test void permutedLists() {
    for (boolean v3 : new boolean[]{false, true}) {
      for (int level : HELPERS) {
        var cn = list(v3, false, new int[]{0, 1}, level);
        var nc = list(v3, false, new int[]{1, 0}, level);
        assertEquals(!PIN, matches(nc, cn));
        assertEquals(!PIN, matches(cn, nc));
        assertEquals(!PIN, cn.getIDCode().equals(nc.getIDCode()));
        var notOC = list(v3, true, new int[]{2, 0}, level);
        assertEquals(PIN, matches(notOC, cn));
      }
      int total = 0;
      for (int mask = 1; mask < 32; mask++) {
        if (Integer.bitCount(mask) < 2) continue;
        for (boolean exclude : new boolean[]{false, true}) {
          var ref = list(v3, exclude, members(mask), cHelperCIP);
          total += permutations(members(mask), 0, ref, v3, exclude, mask);
        }
      }
      assertEquals(640, total);
    }
  }

  private static int permutations(int[] order, int offset, StereoMolecule ref,
                                  boolean v3, boolean exclude, int mask) {
    if (offset == order.length) {
      var m = list(v3, exclude, order, cHelperCIP);
      int[] supplied = Arrays.stream(order).map(i -> ELEMENT[i]).toArray();
      assertArrayEquals(PIN ? supplied : ref.getAtomList(0), m.getAtomList(0));
      assertEquals(!PIN || Arrays.equals(supplied, ref.getAtomList(0)), ref.getIDCode().equals(m.getIDCode()));
      elements(m, mask, exclude);
      return 1;
    }
    int total = 0;
    for (int i = offset; i < order.length; i++) {
      int a = order[offset];
      order[offset] = order[i];
      order[i] = a;
      total += permutations(order, offset + 1, ref, v3, exclude, mask);
      order[i] = order[offset];
      order[offset] = a;
    }
    return total;
  }
}
