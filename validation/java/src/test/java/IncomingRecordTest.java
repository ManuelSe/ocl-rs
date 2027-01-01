import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.mapping.IncomingAccess;
import java.util.*;
import org.junit.jupiter.api.Test;

class IncomingRecordTest {
  @Test
  void pairOrder() {
    int[] indices = {0, 1, 4, 21};
    for (int a : indices)
      for (int b : indices)
        for (int c : indices)
          for (int d : indices) {
            int expected = Integer.compare(22 * a + b, 22 * c + d);
            assertEquals(expected, Integer.signum(IncomingAccess.compare(a, b, c, d)));
          }
  }

  private static StereoMolecule product(boolean reverse, boolean exclude) {
    var m = new StereoMolecule();
    m.setFragment(true);
    for (int z : new int[] {7, 6, 8, 6, 8, 6}) m.addAtom(z);
    m.setAtomMass(2, 18);
    m.setAtomMapNo(0, 7, false);
    m.setAtomMapNo(5, 2, false);
    int[][] edges = {{0, 1, 1}, {1, 2, 2}, {1, 3, 1}, {3, 4, 1}, {4, 5, 1}};
    for (int i = 0; i < edges.length; i++) {
      var e = edges[reverse ? edges.length - i - 1 : i];
      m.addBond(e[0], e[1], e[2] == 2 ? Molecule.cBondTypeDouble : Molecule.cBondTypeSingle);
    }
    if (exclude) {
      int cl = m.addAtom(17);
      m.addBond(3, cl, Molecule.cBondTypeSingle);
      m.setAtomQueryFeature(cl, Molecule.cAtomQFExcludeGroup, true);
    }
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    return m;
  }

  private static void verify(StereoMolecule m, int n, int c) {
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    assertEquals(7, m.getAtoms());
    assertEquals(6, m.getBonds());
    assertEquals(1, m.getConnAtoms(n));
    int carbonyl = m.getConnAtom(n, 0);
    assertEquals(6, m.getAtomicNo(carbonyl));
    assertEquals(3, m.getConnAtoms(carbonyl));
    int heavy = -1, bridge = -1, ether = -1;
    for (int i = 3; i < 7; i++) {
      assertEquals(0, m.getAtomMapNo(i));
      if (i != carbonyl) {
        if (m.getAtomicNo(i) == 6) bridge = i;
        if (m.getAtomicNo(i) == 8) {
          if (m.getAtomMass(i) == 18) heavy = i;
          else ether = i;
        }
      }
    }
    assertTrue(bridge >= 0 && heavy >= 0 && ether >= 0);
    for (int[] e :
        new int[][] {{n, carbonyl}, {carbonyl, bridge}, {bridge, ether}, {ether, c}, {c, 2}})
      assertEquals(1, m.getBondOrder(m.getBond(e[0], e[1])));
    assertEquals(2, m.getBondOrder(m.getBond(carbonyl, heavy)));
    assertEquals(9, m.getAtomicNo(2));
  }

  @Test
  void copyIncoming() {
    for (boolean reverse : new boolean[] {true, false})
      for (boolean exclude : new boolean[] {true, false})
        for (boolean remap : new boolean[] {true, false})
          for (int root = 1; root <= 4; root++) {
            var rule = product(reverse, exclude);
            var target = new StereoMolecule();
            int n = target.addAtom(remap ? 6 : 7), c = target.addAtom(remap ? 7 : 6);
            if (remap) {
              int swap = n;
              n = c;
              c = swap;
            }
            target.addBond(c, target.addAtom(9), Molecule.cBondTypeSingle);
            int[] match = {1, 0};
            int[] ids = new int[8];
            ids[7] = 1;
            ids[2] = 0;
            boolean[] used =
                IncomingAccess.copy(
                    rule, root, target, match, remap ? new int[] {1, 0, 2} : null, ids);
            boolean[] expected = new boolean[exclude ? 7 : 6];
            Arrays.fill(expected, 1, 5, true);
            assertArrayEquals(expected, used);
            verify(target, n, c);
            assertEquals(7, rule.getAtomMapNo(0));
            assertEquals(2, rule.getAtomMapNo(5));
            assertEquals(18, rule.getAtomMass(2));
          }
  }
}
