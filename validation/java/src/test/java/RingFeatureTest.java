import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.RingCollection.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class RingFeatureTest {
  private static final boolean PIN = true;
  private static final int[] MODES = {
    MODE_SMALL_RINGS_ONLY,
    MODE_SMALL_AND_LARGE_RINGS,
    MODE_SMALL_RINGS_AND_AROMATICITY,
    MODE_SMALL_AND_LARGE_RINGS_AND_AROMATICITY
  };

  private static StereoMolecule cycle(int n, boolean edited) {
    StereoMolecule m = new StereoMolecule();
    for (int i = 0; i < n; i++) m.addAtom(6);
    for (int i = 1; i < n; i++) m.addBond(i - 1, i, cBondTypeSingle);
    if (edited) m.ensureHelperArrays(cHelperCIP);
    m.addBond(n - 1, 0, cBondTypeSingle);
    return m;
  }

  @Test
  void freshAndEdited() {
    for (int n = 3; n <= 7; n++)
      for (int mode : MODES)
        for (boolean edited : new boolean[] {false, true}) {
          final int size = n;
          var m = cycle(n, edited);
          if (PIN)
            assertThrows(ArrayIndexOutOfBoundsException.class, () -> new RingCollection(m, mode));
          else checkCycle(new RingCollection(m, mode), size);
          var viaHelper = cycle(n, edited);
          if (PIN)
            assertThrows(ArrayIndexOutOfBoundsException.class, () -> new RingHelper(viaHelper));
          else assertEquals(n, new RingHelper(viaHelper).getLargestRingSize());
        }
  }

  static void checkCycle(RingCollection rc, int n) {
    assertEquals(1, rc.getSize());
    assertEquals(n, rc.getRingSize(0));
    for (int i = 0; i < n; i++) {
      assertEquals(n, rc.getAtomRingSize(i));
      assertEquals(n, rc.getBondRingSize(i));
    }
  }

  @Test
  void preparedCounts() {
    for (int n = 3; n <= 12; n++)
      for (int mode : MODES)
        for (int helper : new int[] {cHelperNeighbours, cHelperRings, cHelperCIP}) {
          var m = cycle(n, true);
          m.ensureHelperArrays(helper);
          var rc = new RingCollection(m, mode);
          if (n <= 7) checkCycle(rc, n);
          else {
            assertEquals(0, rc.getSize());
            for (int i = 0; i < n; i++) {
              assertEquals(mode == MODES[1] || mode == MODES[3] ? n : 0, rc.getBondRingSize(i));
              assertEquals(rc.getBondRingSize(i), rc.getAtomRingSize(i));
            }
          }
          checkCycle(new RingCollection(m, mode, n), n);
          var h = new RingHelper(m);
          checkCycle(h.getRingCollection(), n);
          assertEquals(n, h.getLargestRingSize());
        }
  }

  private static StereoMolecule fused(int phase, int shift, boolean flip) {
    var m = cycle(10, false);
    for (int i = phase; i < 10; i += 2) m.setBondType(i, cBondTypeDouble);
    int other = (shift + (flip ? 6 : 4)) % 10;
    m.addBond(shift, other, cBondTypeSingle);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  @Test
  void sharedSize() {
    for (int shift = 0; shift < 10; shift++)
      for (int phase = 0; phase < 2; phase++)
        for (boolean flip : new boolean[] {false, true}) {
          var m = fused(phase, shift, flip);
          var rc = new RingCollection(m, MODE_SMALL_RINGS_AND_AROMATICITY);
          assertEquals(2, rc.getSize());
          for (int r = 0; r < 2; r++) {
            assertTrue(rc.isAromatic(r));
            assertTrue(rc.isDelocalized(r));
            assertTrue(rc.isBondMember(r, 10));
          }
          assertFalse(rc.isAromaticBond(10));
          assertFalse(rc.isDelocalizedBond(10));
          assertEquals(PIN ? 0 : 5, rc.getBondRingSize(10));
        }
  }

  @Test
  void fusedTopology() {
    for (int shift = 0; shift < 10; shift++)
      for (int phase = 0; phase < 2; phase++)
        for (int mode : MODES) {
          var m = fused(phase, shift, false);
          var rc = new RingCollection(m, mode);
          assertEquals(2, rc.getSize());
          for (int r = 0; r < 2; r++) {
            int n = rc.getRingSize(r);
            assertTrue(n == 5 || n == 7);
            int[] a = rc.getRingAtoms(r), b = rc.getRingBonds(r);
            for (int i = 0; i < 10; i++) {
              int offset = Math.floorMod(i - shift, 10);
              boolean atom = n == 5 ? offset <= 4 : offset == 0 || offset >= 4;
              boolean bond = (n == 5) == (offset < 4);
              assertEquals(atom, rc.isAtomMember(r, i));
              assertEquals(bond, rc.isBondMember(r, i));
              assertEquals(atom ? i : -1, atom ? a[rc.getAtomIndex(r, i)] : rc.getAtomIndex(r, i));
              assertEquals(bond ? i : -1, bond ? b[rc.getBondIndex(r, i)] : rc.getBondIndex(r, i));
              assertEquals(offset < 4 ? 5 : 7, rc.getBondRingSize(i));
              assertEquals(offset <= 4 ? 5 : 7, rc.getAtomRingSize(i));
              if (bond) assertEquals(r, rc.getSharedRing(i, 10));
              assertEquals(-1, rc.getSharedRing(shift, (shift + 4) % 10));
            }
            for (int i = -3 * n; i <= 3 * n; i++) {
              int j = rc.validateMemberIndex(r, i);
              assertEquals(Math.floorMod(i, n), j);
              assertEquals(b[j], m.getBond(a[j], a[(j + 1) % n]));
            }
          }
          if (mode != MODE_SMALL_RINGS_AND_AROMATICITY) assertEquals(5, rc.getBondRingSize(10));
        }
  }

  @Test
  void aromaticSites() {
    for (int z : new int[] {6, 7, 8, 16})
      for (int pos = 0; pos < 5; pos++) {
        var m = cycle(5, false);
        m.setAtomicNo(pos, z);
        m.setBondType((pos + 1) % 5, cBondTypeDouble);
        m.setBondType((pos + 3) % 5, cBondTypeDouble);
        m.ensureHelperArrays(cHelperNeighbours);
        var rc = new RingCollection(m, MODE_SMALL_RINGS_AND_AROMATICITY);
        assertEquals(z != 6, rc.isAromatic(0));
        if (z != 6) assertEquals(pos, rc.getRingAtoms(0)[rc.getHeteroPosition(0)]);
        for (int i = 0; i < 5; i++) {
          assertEquals(z != 6, rc.isAromaticAtom(i));
          assertEquals(z != 6, rc.isHeteroAromaticAtom(i));
          assertEquals(z != 6, rc.isAromaticBond(i));
          assertEquals(z != 6, rc.isHeteroAromaticBond(i));
          assertFalse(rc.isDelocalizedAtom(i));
          assertFalse(rc.isDelocalizedBond(i));
        }
      }
    for (int z : new int[] {6, 7})
      for (int phase = 0; phase < 2; phase++) {
        var m = cycle(6, false);
        m.setAtomicNo(2, z);
        for (int i = phase; i < 6; i += 2) m.setBondType(i, cBondTypeDouble);
        m.ensureHelperArrays(cHelperNeighbours);
        var rc = new RingCollection(m, MODE_SMALL_RINGS_AND_AROMATICITY);
        for (int i = 0; i < 6; i++) {
          assertTrue(rc.isAromaticAtom(i) && rc.isDelocalizedAtom(i));
          assertTrue(rc.isAromaticBond(i) && rc.isDelocalizedBond(i));
          assertEquals(z == 7, rc.isHeteroAromaticAtom(i));
          assertEquals(z == 7, rc.isHeteroAromaticBond(i));
        }
      }
  }

  @Test
  void amides() {
    for (int oxygen : new int[] {8, 16})
      for (boolean methyl : new boolean[] {false, true}) {
        var m = cycle(6, false);
        m.setAtomicNo(0, 7);
        m.setBondType(2, cBondTypeDouble);
        m.setBondType(4, cBondTypeDouble);
        m.addBond(1, m.addAtom(oxygen), cBondTypeDouble);
        if (methyl) m.addBond(0, m.addAtom(6), cBondTypeSingle);
        m.ensureHelperArrays(cHelperNeighbours);
        var rc = new RingCollection(m, MODE_SMALL_RINGS_ONLY);
        for (int i = 0; i < m.getBonds(); i++)
          assertEquals(i == 0 && !methyl, rc.qualifiesAsAmideTypeBond(i));
        for (boolean t : new boolean[] {false, true}) {
          boolean[] aromatic = {false}, deloc = {false};
          rc.determineAromaticity(aromatic, deloc, new int[1], t);
          assertEquals(t && !methyl, aromatic[0]);
          assertFalse(deloc[0]);
        }
      }
    for (int z : new int[] {5, 6, 7, 8, 15, 16, 33, 34}) assertTrue(qualifiesAsAromaticAtomicNo(z));
    for (int z : new int[] {1, 2, 9, 10, 17, 18, 35}) assertFalse(qualifiesAsAromaticAtomicNo(z));
  }
}
