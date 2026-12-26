import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.SortedStringList;
import com.actelion.research.util.SortedList;
import java.util.Arrays;
import org.junit.jupiter.api.Test;

class OrderedKeysAuditTest {
  // With 65 possible keys, 17 visits each residue exactly once modulo 65.
  // Compute ranks by counting occupied slots, independent of either binary search.
  @Test
  void everyGapAndBothSidesOfPowersOfTwo() {
    var numbers = new SortedList<Integer>();
    var labels = new SortedStringList();
    int count = 65;
    // Insert even keys so every adjacent pair has an absent probe between them.
    boolean[] present = new boolean[2 * count - 1];
    for (int size = 0; size <= count; size++) {
      assertEquals(size, numbers.size());
      assertEquals(size, labels.getSize());
      int rank = 0;
      for (int key = -1; key <= present.length; key++) {
        boolean found = key >= 0 && key < present.length && present[key];
        String label = Character.toString(33 + key);
        int index = found ? rank : -1;
        assertEquals(index, labels.getListIndex(label));
        assertEquals(found, labels.contains(label));
        assertEquals(index, numbers.getIndex(key));
        assertEquals(found, numbers.contains(key));
        assertEquals(found ? rank : -1 - rank, numbers.getIndexOrInsertIndex(key));
        assertEquals(rank, numbers.getIndexBelowEqual(key));
        assertEquals(found ? rank + 1 : rank, numbers.getIndexAboveEqual(key));
        if (found) {
          assertEquals(key, numbers.get(rank));
          assertEquals(label, labels.getStringAt(rank));
          rank++;
        }
      }
      if (size == count) break;
      int key = 2 * ((17 * size) % count);
      int before = 0;
      for (int i = 0; i < key; i++) if (present[i]) before++;
      String label = Character.toString(33 + key);
      assertEquals(before, numbers.add(key));
      assertEquals(before, labels.addString(label));
      assertEquals(before, numbers.add(key));
      assertFalse(numbers.addIfNew(key));
      assertEquals(-1, labels.addString(label));
      present[key] = true;
    }
  }

  @Test
  void utf16PrefixesAndIndependentSnapshots() {
    // U+10000 begins with D800 in UTF-16, before the single code unit E000.
    String[] expected = {"", "A", "AA", "a", "e\u0301", "é", "\uD800\uDC00", "\uE000"};
    var forward = new SortedStringList();
    var backward = new SortedStringList();
    for (int i = 0; i < expected.length; i++) {
      assertEquals(i, forward.addString(expected[i]));
      assertEquals(0, backward.addString(expected[expected.length - 1 - i]));
    }
    assertTrue(forward.equals(backward));
    assertArrayEquals(expected, backward.toArray());
    String[] copy = backward.toArray();
    copy[0] = "changed";
    assertArrayEquals(expected, backward.toArray());
    backward.removeAllStrings();
    assertEquals(0, backward.getSize());
    assertFalse(forward.equals(backward));
    for (String s : expected) backward.addString(s.isEmpty() ? "!" : s);
    assertFalse(forward.equals(backward));
    assertThrows(IndexOutOfBoundsException.class, () -> forward.getStringAt(-1));
    assertThrows(IndexOutOfBoundsException.class, () -> forward.getStringAt(expected.length));
    assertThrows(NullPointerException.class, () -> forward.addString(null));
    assertArrayEquals(expected, forward.toArray());
  }

  @Test
  void comparatorDefinesDuplicateConnections() {
    var keys = new SortedList<int[]>(Arrays::compare);
    var copy = new SortedList<int[]>(Arrays::compare);
    int[] first = {4, 7};
    assertTrue(keys.addIfNew(first));
    assertTrue(keys.addIfNew(new int[] {4}));
    assertTrue(keys.addIfNew(new int[] {7, 4}));
    assertFalse(keys.addIfNew(first.clone()));
    assertEquals(1, keys.add(first.clone()));
    assertSame(first, keys.get(1));
    assertEquals(-3, keys.getIndexOrInsertIndex(new int[] {4, 8}));
    assertFalse(keys.equals(copy));
    copy.add(new int[] {7, 4});
    copy.add(first.clone());
    copy.add(new int[] {4});
    assertTrue(keys.equals(copy));
    copy.remove(1);
    copy.add(new int[] {4, 8});
    assertFalse(keys.equals(copy));
    int[][] buffer = new int[5][1];
    int[] untouched = buffer[4];
    assertSame(buffer, keys.toArray(buffer));
    assertArrayEquals(new int[] {4}, buffer[0]);
    assertSame(first, buffer[1]);
    assertArrayEquals(new int[] {7, 4}, buffer[2]);
    assertNull(buffer[3]);
    assertSame(untouched, buffer[4]);
  }

  @Test
  void removalAndInvalidIndices() {
    var keys = new SortedList<Integer>();
    var other = new SortedList<Integer>();
    assertTrue(keys.equals(other));
    for (int n : new int[] {0, Integer.MAX_VALUE, Integer.MIN_VALUE}) {
      assertTrue(keys.addIfNew(n));
      other.add(n);
    }
    assertTrue(keys.equals(other));
    keys.remove(1);
    assertEquals(-2, keys.getIndexOrInsertIndex(0));
    other.remove(0);
    assertFalse(keys.equals(other));
    assertNull(keys.get(-1));
    assertNull(keys.get(Integer.MIN_VALUE));
    assertThrows(IndexOutOfBoundsException.class, () -> keys.get(2));
    assertThrows(IndexOutOfBoundsException.class, () -> keys.remove(-1));
    assertThrows(NullPointerException.class, () -> keys.add(null));
    assertArrayEquals(
        new Integer[] {Integer.MIN_VALUE, Integer.MAX_VALUE}, keys.toArray(new Integer[0]));
    keys.removeAll();
    assertEquals(0, keys.size());
    assertEquals(0, keys.add(0));
  }
}
