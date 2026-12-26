import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.CanonizerBaseValue;
import com.actelion.research.chem.Coordinates;
import com.actelion.research.chem.descriptor.DescriptorEncoder;
import com.actelion.research.chem.forcefield.mmff.PeriodicTable;
import com.actelion.research.chem.forcefield.mmff.SortedPair;
import java.util.HashSet;
import java.util.TreeSet;
import org.junit.jupiter.api.Test;

class BoundaryAuditTest {
  @Test void pairIdentityAndOrdering() {
    var sorted = new TreeSet<SortedPair>();
    var hashed = new HashSet<SortedPair>();
    int[] values = {Integer.MIN_VALUE, -1, 0, 1, Integer.MAX_VALUE};
    for (int i : values)
      for (int j : values) {
        var key = new SortedPair(i, j);
        assertTrue(key.equals(key));
        assertFalse(key.equals(null));
        assertFalse(key.equals("pair"));
        assertEquals(key, new SortedPair(j, i));
        sorted.add(key);
        hashed.add(key);
        for (int k : values)
          for (int l : values) {
            int order = Integer.compare(Math.max(i, j), Math.max(k, l));
            if (order == 0) order = Integer.compare(Math.min(i, j), Math.min(k, l));
            var other = new SortedPair(k, l);
            assertEquals(order == 0, key.equals(other));
            assertEquals(order, Integer.signum(key.compareTo(other)));
            if (order == 0) assertEquals(key.hashCode(), other.hashCode());
          }
      }
    assertEquals(15, sorted.size());
    assertEquals(sorted, hashed);
  }

  @Test void parameterRows() {
    // Compatibility codes, not IUPAC period numbers. Index 55 probes the fallback.
    int z = 0;
    for (int[] block : new int[][] {
        {1, 0, 0}, {1, 0, 1}, {8, 1, 2}, {8, 2, 3}, {2, 3, 4},
        {10, 3, 40}, {6, 3, 4}, {2, 4, 5}, {10, 4, 50}, {6, 4, 5}, {1, 0, 0}}) {
      for (int i = 0; i < block[0]; i++) {
        z++;
        assertEquals(block[1], PeriodicTable.row(z));
        assertEquals(block[2], PeriodicTable.rowtm(z));
      }
    }
    assertEquals(55, z);
  }

  @Test void zeroDirectionSentinel() {
    var zero = new Coordinates();
    var x = new Coordinates(1, 0, 0);
    assertEquals(0, zero.getAngle(x));
    assertEquals(0, x.getAngle(zero));
    var copy = zero.unitC();
    assertNotSame(zero, copy);
    assertEquals(0, zero.dist());
    assertEquals(0, x.distance(copy));
    assertSame(zero, zero.unit());
    assertEquals(0, x.distance(zero));
  }

  @Test void boxFacesAndOrder() {
    var bounds = new Coordinates[]{new Coordinates(-2,-2,-2), new Coordinates(2,2,2)};
    var zero = new Coordinates();
    for (int axis = 0; axis < 3; axis++)
      for (int sign : new int[]{-1, 1}) {
        var a = new double[3];
        a[axis] = 2 * sign;
        assertTrue(new Coordinates(a[0], a[1], a[2]).insideBounds(bounds));
        a[axis] = sign * Math.nextUp(2.0);
        assertFalse(new Coordinates(a[0], a[1], a[2]).insideBounds(bounds));
        for (int i = axis + 1; i < 3; i++) a[i] = -100 * sign;
        var point = new Coordinates(a[0], a[1], a[2]);
        assertEquals(sign, point.compareTo(zero));
        assertEquals(-sign, zero.compareTo(point));
      }
  }

  @Test void emptyDescriptorInputs() {
    var encoder = new DescriptorEncoder();
    byte[] empty = {};
    for (int round = 0; round < 2; round++) {
      assertNull(encoder.decode(empty));
      assertNull(encoder.decodeLong(empty));
      assertNull(encoder.decodeCounts(empty));
      assertNull(encoder.decodeIntArray(empty));
      assertNull(encoder.decodeIntArray2D(empty));
      assertNull(encoder.decodePairs(empty));
      int[] words = {0, -1, 0x7fff8000};
      assertArrayEquals(words, encoder.decode(encoder.encode(words)));
    }
  }

  @Test void differentRankWidths() {
    var left = new CanonizerBaseValue(2);
    var right = new CanonizerBaseValue(2);
    left.init(0);
    right.init(1);
    left.add(62, 0);
    right.add(62, 0);
    assertEquals(0, left.compareTo(right));
    right.add(2, 0);
    assertTrue(CanonizerBaseValue.class.desiredAssertionStatus());
    assertThrows(AssertionError.class, () -> left.compareTo(right));
    left.add(2, 1);
    assertTrue(left.compareTo(right) > 0);
  }
}
