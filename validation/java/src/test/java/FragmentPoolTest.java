import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.properties.complexity.ContainerFragBondsSolutions;
import com.actelion.research.chem.properties.complexity.IBitArray;
import java.util.*;
import org.junit.jupiter.api.Test;

class FragmentPoolTest {
  private static final int[] BONDS = {0,1,30,31,32,62,63,64,65,95,96,127};
  private static final int CAPACITY = 8192;

  private static Set<Integer> selected(IBitArray record) {
    var indices = new TreeSet<Integer>();
    for (int i = 0; i < 128; i++) if (record.isBitSet(i)) indices.add(i);
    return indices;
  }

  private static void checkBuckets(ContainerFragBondsSolutions pool, Set<Set<Integer>> expected) {
    assertEquals(expected.size(), pool.getTotalSizeResults());
    assertEquals(CAPACITY - expected.size(), pool.getAvailable());
    var actual = new HashSet<Set<Integer>>();
    var slots = new HashSet<Integer>();
    for (int size = 1; size <= 7; size++) {
      var bucket = pool.getList(size);
      for (var record : bucket) {
        var set = selected(record);
        assertEquals(size, set.size());
        assertTrue(actual.add(set));
        assertTrue(slots.add(record.getIndex()));
      }
      int count = bucket.size();
      bucket.clear();
      assertEquals(count, pool.getList(size).size());
    }
    assertEquals(expected, actual);
  }

  @Test
  void subsetBucketsAndRecycling() {
    var pool = new ContainerFragBondsSolutions(128, CAPACITY);
    assertEquals(CAPACITY, pool.getCapacity());
    assertEquals(128, pool.getMaximumNumberBondsInMolecule());
    assertEquals(128, pool.getSizeBinaryArray());
    assertTrue(pool.getMaximumCapacityBondsInFragment() >= 7);
    pool.setBondsMolecule(128);
    assertEquals(128, pool.getBondsMolecule());
    var expected = new HashSet<Set<Integer>>();
    for (int mask = 1; mask < (1 << BONDS.length); mask++) {
      if (Integer.bitCount(mask) > 7) continue;
      var forward = pool.get();
      var reverse = pool.get();
      var set = new TreeSet<Integer>();
      for (int i = 0; i < BONDS.length; i++) {
        if ((mask & (1 << i)) != 0) {
          forward.setBit(BONDS[i]);
          set.add(BONDS[i]);
        }
        int j = BONDS.length - i - 1;
        if ((mask & (1 << j)) != 0) reverse.setBit(BONDS[j]);
      }
      assertTrue(expected.add(set));
      assertEquals(set.size(), pool.getBitsSet(forward));
      pool.calculateHash(forward);
      pool.calculateHash(reverse);
      assertEquals(forward.hashCode(), reverse.hashCode());
      assertTrue(pool.addFacultative(forward));
      assertFalse(pool.addFacultative(reverse));
    }
    assertEquals(3301, expected.size());
    checkBuckets(pool, expected);
    for (int size : new int[] {3, 1, 7, 4, 5, 6, 2}) {
      pool.reset(size);
      pool.reset(size);
      expected.removeIf(s -> s.size() == size);
      checkBuckets(pool, expected);
    }
  }

  @Test
  void extensionAndNewMolecule() {
    var pool = new ContainerFragBondsSolutions(128, CAPACITY);
    for (int length : new int[] {128, 7, 65, 32, 127}) {
      pool.reset();
      pool.setBondsMolecule(length);
      var expected = new HashSet<Set<Integer>>();
      for (int i = 0; i < length; i++) {
        IBitArray edge = pool.get();
        assertTrue(selected(edge).isEmpty());
        edge.setBit(i);
        assertTrue(pool.addFacultative(edge));
        expected.add(Set.of(i));
        if (i == 0) continue;
        var child = pool.getWithCopy(edge);
        child.setBit(i-1);
        assertEquals(Set.of(i), selected(edge));
        assertEquals(Set.of(i-1,i), selected(child));
        assertTrue(pool.addFacultative(child));
        expected.add(Set.of(i-1,i));
      }
      assertEquals(2*length-1, expected.size());
      checkBuckets(pool, expected);
    }
  }
}
