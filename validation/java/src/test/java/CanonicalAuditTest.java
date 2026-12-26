import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.CanonizerBaseValue;
import com.actelion.research.chem.Canonizer;
import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.StereoMolecule;
import java.util.Random;
import org.junit.jupiter.api.Test;

class CanonicalAuditTest {
  private static CanonizerBaseValue pack(int prefix, int width, long data) {
    var v = new CanonizerBaseValue(2);
    v.init(17);
    v.add(prefix, 0);
    v.add(width, data);
    return v;
  }

  private static CanonizerBaseValue query(int flag) {
    var v = new CanonizerBaseValue(4);
    v.init(11);
    v.add(12, 1);
    for (int i = 6; i > 0; i--) v.add(35, ((long) i << 23) | (i == 1 ? flag : 0));
    return v;
  }

  private static String queryIdentity(int n, boolean swap) {
    var m = new StereoMolecule(n, n);
    m.setFragment(true);
    int first = m.addBond(m.addAtom(6), m.addAtom(6), 1);
    int second = m.addBond(m.addAtom(6), m.addAtom(6), 1);
    int marked = swap ? second : first;
    m.setBondQueryFeature(marked, Molecule.cBondQFRing, true);
    int sulfur = m.addAtom(16);
    for (int i = 0; i < 6; i++) m.addBond(sulfur, m.addAtom(9), 1);
    var random = new Random(47);
    int last = -1;
    while (m.getAllAtoms() < n) {
      int next = m.addAtom(random.nextBoolean() ? 6 : 7);
      if (last >= 0) m.addBond(last, next, 1);
      last = next;
    }
    m.ensureHelperArrays(Molecule.cHelperRings);
    assertEquals(n, m.getAtoms());
    assertEquals(Molecule.cBondQFRing, m.getBondQueryFeatures(marked));
    return new Canonizer(m, Canonizer.CREATE_SYMMETRY_RANK).getIDCode();
  }

  @Test
  void longRemainder() {
    assertNotEquals(queryIdentity(2048, false), queryIdentity(2048, true));
    var low = pack(62, 33, 0);
    var high = pack(62, 33, 2);
    // canonical-001. The pin masks with an int when at least 32 bits remain.
    assertArrayEquals(new long[] {0, 0}, high.mValue);
    assertEquals(0, low.compareTo(high));
    assertEquals(0, query(2).compareTo(query(0)));
    for (int remaining = 32; remaining <= 62; remaining++) {
      long mask = Long.MAX_VALUE >>> (63 - remaining);
      assertEquals((1L << (remaining - 32)) - 1, pack(62, remaining + 1, mask).mValue[1]);
    }
  }

  @Test
  void shortRemainder() {
    assertEquals(queryIdentity(2047, false), queryIdentity(2047, true));
    for (int bits = 1; bits <= 31; bits++) {
      long low = Long.MAX_VALUE >>> (63 - bits);
      var v = pack(62, bits + 1, low);
      assertArrayEquals(new long[] {0, low}, v.mValue);
      assertEquals(17, v.getAtom());
      assertEquals(0, v.compareTo(pack(62, bits + 1, low)));
      assertTrue(v.compareTo(pack(62, bits + 1, low - 1)) > 0);
      v.init(8);
      assertEquals(8, v.getAtom());
      assertArrayEquals(new long[2], v.mValue);
      v.add(63, 12);
      v.add(1, 0);
      v.add(1L);
      assertArrayEquals(new long[] {12, 1}, v.mValue);
    }
  }

  @Test
  void rankFieldBoundaries() {
    // Concatenate fields in unbounded arithmetic before splitting into 63-bit words.
    int differences = 0;
    for (int first = 1; first <= 63; first++) {
      var prefix = java.math.BigInteger.ONE.shiftLeft(first).subtract(java.math.BigInteger.ONE);
      for (int second = 1; second <= 63; second++) {
        var suffix = java.math.BigInteger.ONE.shiftLeft(second).subtract(java.math.BigInteger.ONE);
        var whole = prefix.shiftLeft(second).or(suffix);
        int tail = Math.max(0, first + second - 63);
        var high = whole.shiftRight(tail);
        var low = whole.subtract(high.shiftLeft(tail));
        var packed = new CanonizerBaseValue(2);
        packed.init(7);
        packed.add(first, prefix.longValueExact());
        packed.add(second, suffix.longValueExact());
        assertEquals(high.longValueExact(), packed.mValue[0]);
        boolean mismatch = low.longValueExact() != packed.mValue[1];
        boolean wideSplit = first < 63 && tail >= 32;
        assertEquals(true && wideSplit, mismatch);
        if (mismatch) differences++;
      }
    }
    assertEquals(496, differences);
  }
}
