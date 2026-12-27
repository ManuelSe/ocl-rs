import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class GraphEditTest {
  // A cyclopropyl group with a pendant hydroxyl, drawn with alternating endpoint order.
  private static final int[][] EDGES = {{0, 1}, {2, 1}, {2, 0}, {0, 3}};

  private static StereoMolecule query() {
    var m = new StereoMolecule(1, 1);
    for (int i = 0; i < 4; i++) m.setAtomMapNo(m.addAtom(i == 3 ? 8 : 6), i + 7, false);
    m.setAtomList(3, new int[] {8, 16});
    for (int b = 0; b < 4; b++) {
      int[] e = EDGES[b];
      assertEquals(b, m.addBondNoChecks(e[0], e[1], cBondTypeSingle));
      m.setBondQueryFeature(b, b == 3 ? cBondQFNotRing : cBondQFRing, true);
      m.setBondForegroundHiliting(b, b == 2);
    }
    return m;
  }

  private static void checkEdge(Molecule m, int b, int original, int[] map) {
    for (int end = 0; end < 2; end++)
      assertEquals(map[EDGES[original][end]], m.getBondAtom(end, b));
    assertEquals(original == 3 ? cBondQFNotRing : cBondQFRing, m.getBondQueryFeatures(b));
    assertEquals(original == 2, m.isBondForegroundHilited(b));
  }

  @Test
  void mixedMarks() {
    for (int deleted = 0; deleted < 16; deleted++)
      for (int cuts = 0; cuts < 16; cuts++) {
        var m = query();
        var parallel = query();
        int[] map = new int[4], onlyAtoms = new int[4];
        int[] list = new int[Integer.bitCount(deleted)];
        int count = 0, k = list.length;
        for (int a = 0; a < 4; a++) {
          boolean omit = (deleted & (1 << a)) != 0;
          map[a] = omit ? -1 : count++;
          if (omit) {
            m.markAtomForDeletion(a);
            list[--k] = a;
          }
          assertEquals(omit, m.isAtomMarkedForDeletion(a));
        }
        int edges = 0;
        for (int b = 0; b < 4; b++) {
          int[] pair = EDGES[b];
          onlyAtoms[b] = map[pair[0]] < 0 || map[pair[1]] < 0 ? -1 : edges++;
          boolean omit = (cuts & (1 << b)) != 0;
          if (omit) m.markBondForDeletion(b);
          assertEquals(omit, m.isBondMarkedForDeletion(b));
        }
        assertArrayEquals(onlyAtoms, parallel.getDeleteAtomsBondMap(list));
        parallel.deleteAtoms(list);
        for (int b = 3; b >= 0; b--)
          if ((cuts & (1 << b)) != 0 && onlyAtoms[b] != -1) parallel.deleteBond(onlyAtoms[b]);
        assertArrayEquals((cuts | deleted) == 0 ? null : map, m.deleteMarkedAtomsAndBonds());
        assertNull(m.deleteMarkedAtomsAndBonds());
        assertEquals(count, m.getAllAtoms());
        assertEquals(count, parallel.getAllAtoms());
        for (int a = 0; a < 4; a++)
          if (map[a] != -1) {
            assertEquals(a + 7, m.getAtomMapNo(map[a]));
            if (a == 3) assertArrayEquals(new int[] {8, 16}, m.getAtomList(map[a]));
          }
        int next = 0;
        for (int b = 0; b < 4; b++)
          if ((cuts & (1 << b)) == 0 && onlyAtoms[b] != -1) {
            checkEdge(m, next, b, map);
            checkEdge(parallel, next, b, map);
            next++;
          }
        assertEquals(next, m.getAllBonds());
        assertEquals(next, parallel.getAllBonds());
      }
  }

  @Test
  void copyAndPermute() {
    var src = query();
    int[] map = {3, 1, 0, 2};
    var dest = new StereoMolecule(1, 1);
    src.copyMoleculeProperties(dest);
    assertTrue(dest.isFragment());
    for (int original : new int[] {2, 1, 3, 0})
      assertEquals(map[original], src.copyAtom(dest, original, 0, 0));
    for (int b = 3; b >= 0; b--) {
      int[] pair = EDGES[b];
      int n =
          (b & 1) == 0
              ? src.copyBond(dest, b, 0, 0, map, false)
              : src.copyBond(dest, b, 0, 0, map[pair[0]], map[pair[1]], false);
      assertEquals(3 - b, n);
      checkEdge(dest, n, b, map);
    }
    dest.swapBonds(0, 3);
    dest.swapBonds(1, 2);
    for (int b = 0; b < 4; b++) checkEdge(dest, b, b, map);
    dest.getAtomList(map[3])[0] = 7;
    assertArrayEquals(new int[] {8, 16}, src.getAtomList(3));
    dest.removeBondHiliting();
    assertFalse(dest.isBondForegroundHilited(2));
    assertTrue(src.isBondForegroundHilited(2));
    var plain = new StereoMolecule();
    for (int i = 0; i < 4; i++) src.copyAtom(plain, i, 0, 0);
    assertNull(plain.getAtomList(3));
    src.copyBond(plain, 3, 0, 0, null, false);
    assertEquals(0, plain.getBondQueryFeatures(0));
  }

  @Test
  void maskedCycle() {
    var src = query();
    for (int bits = 0; bits < 16; bits++) {
      boolean[] mask = new boolean[4];
      boolean[] keep = new boolean[4];
      for (int b = 0; b < 4; b++)
        if ((bits & (1 << b)) != 0) {
          mask[b] = true;
          for (int a : EDGES[b]) keep[a] = true;
        }
      int[] map = new int[4];
      int n = 0;
      for (int a = 0; a < 4; a++) map[a] = keep[a] ? n++ : -1;
      var dst = query();
      assertArrayEquals(map, src.copyMoleculeByBonds(dst, mask, false, null));
      assertEquals(n, dst.getAllAtoms());
      assertEquals(Integer.bitCount(bits), dst.getAllBonds());
      assertTrue(dst.isFragment());
      int index = 0;
      for (int b = 0; b < 4; b++) if (mask[b]) checkEdge(dst, index++, b, map);
    }
  }

  @Test
  void bondActions() {
    var m = new StereoMolecule();
    int c = m.addAtom(6), other = m.addAtom(6);
    assertEquals(0, m.addOrChangeBond(c, other, cBondTypeSingle));
    for (int type : new int[] {cBondTypeDouble, cBondTypeCross, cBondTypeTriple, cBondTypeSingle}) {
      m.ensureHelperArrays(cHelperRings);
      assertTrue(m.changeBond(0, cBondTypeIncreaseOrder));
      assertEquals(type, m.getBondType(0));
    }
    m.setBondQueryFeature(0, cBondQFNotRing, true);
    assertEquals(0, m.addOrChangeBond(other, c, cBondTypeDouble));
    assertEquals(0, m.getBondQueryFeatures(0));
    assertEquals(1, m.getAllBonds());
    assertEquals(2, m.getBondOrder(0));
    var hf = new StereoMolecule();
    hf.addBond(hf.addAtom(9), hf.addAtom(1), cBondTypeSingle);
    hf.ensureHelperArrays(cHelperRings);
    assertFalse(hf.changeBond(0, cBondTypeDouble));
    assertFalse(hf.changeBond(0, cBondTypeIncreaseOrder));
    assertEquals(1, hf.getBondOrder(0));
  }

  @Test
  void deletionAtCoordinates() {
    for (boolean picked : new boolean[] {false, true})
      for (int b = 0; b < 3; b++) {
        var m = new StereoMolecule();
        for (int i = 0; i < 4; i++) m.setAtomX(m.addAtom(6), i * 2);
        for (int i = 0; i < 3; i++) m.addBond(i, i + 1, cBondTypeSingle);
        assertFalse(m.deleteAtomOrBond(-10, 20));
        if (picked) assertTrue(m.deleteAtomOrBond(2 * b + 1, 0));
        else m.deleteBondAndSurrounding(b);
        assertEquals(b == 1 ? 4 : 3, m.getAllAtoms());
        assertEquals(2, m.getAllBonds());
        assertEquals(b == 0 ? 2 : 0, m.getAtomX(0));
        assertEquals(b == 2 ? 4 : 6, m.getAtomX(m.getAllAtoms() - 1));
        assertTrue(m.deleteAtomOrBond(m.getAtomX(0), 0));
        assertEquals(1, m.getAllBonds());
      }
  }
}
