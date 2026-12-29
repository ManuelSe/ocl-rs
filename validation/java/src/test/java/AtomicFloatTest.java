import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.concurrent.AtomicFloat;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.concurrent.*;
import org.junit.jupiter.api.Test;

class AtomicFloatTest {
  private static final int[] WORDS = {
      0, 0x80000000, 1, 0x80000001, 0x007fffff, 0x00800000,
      0x3f800000, 0xbf800000, 0x7f7fffff, 0xff7fffff,
      0x7f800000, 0xff800000, 0x7fc00000, 0x7fc01234, 0xffc04321
  };

  private static int stored(int word) {
    return (word & 0x7fffffff) > 0x7f800000 ? 0x7fc00000 : word;
  }

  private static void bits(int expected, float actual) {
    assertEquals(expected, Float.floatToRawIntBits(actual));
  }

  @Test
  void exchange() {
    AtomicFloat cell = new AtomicFloat();
    bits(0, cell.get());
    for (int first : WORDS) {
      float a = Float.intBitsToFloat(first);
      bits(stored(first), new AtomicFloat(a).floatValue());
      for (int second : WORDS) {
        float b = Float.intBitsToFloat(second);
        cell.set(a);
        bits(stored(first), cell.getAndSet(b));
        bits(stored(second), cell.get());
        boolean equal = stored(first) == stored(second);
        assertEquals(equal, cell.compareAndSet(a, 2f));
        bits(equal ? 0x40000000 : stored(second), cell.floatValue());
        cell.set(b);
        boolean changed = cell.weakCompareAndSet(a, -2f);
        // A weak comparison can fail spuriously, but cannot match unequal bits.
        if (changed) assertTrue(equal);
        bits(changed ? 0xc0000000 : stored(second), cell.get());
      }
    }
  }

  @Test
  void numericViews() {
    AtomicFloat cell = new AtomicFloat();
    float[] values = {0f, -0f, 1.875f, -1.875f, 0x1p31f, -0x1p31f, 0x1p63f, -0x1p63f,
        Float.MAX_VALUE, Float.NEGATIVE_INFINITY, Float.POSITIVE_INFINITY, Float.NaN};
    int[] ints = {0, 0, 1, -1, Integer.MAX_VALUE, Integer.MIN_VALUE, Integer.MAX_VALUE,
        Integer.MIN_VALUE, Integer.MAX_VALUE, Integer.MIN_VALUE, Integer.MAX_VALUE, 0};
    long[] longs = {0, 0, 1, -1, 2147483648L, -2147483648L, Long.MAX_VALUE, Long.MIN_VALUE,
        Long.MAX_VALUE, Long.MIN_VALUE, Long.MAX_VALUE, 0};
    for (int i = 0; i < values.length; i++) {
      cell.set(values[i]);
      assertEquals(ints[i], cell.intValue());
      assertEquals(longs[i], cell.longValue());
      assertEquals((double) values[i], cell.doubleValue());
    }
  }

  @Test
  void simultaneousUpdates() throws Exception {
    int workers = 4;
    var pool = Executors.newFixedThreadPool(workers);
    try {
      for (int round = 0; round < 16; round++) {
        AtomicFloat winner = new AtomicFloat(-0f);
        AtomicFloat sequence = new AtomicFloat(0);
        var gate = new CyclicBarrier(workers);
        var futures = new ArrayList<Future<List<Integer>>>();
        for (int i = 1; i <= workers; i++) {
          int token = i;
          futures.add(pool.submit(() -> {
            gate.await(10, TimeUnit.SECONDS);
            boolean won = winner.compareAndSet(-0f, token);
            float old = sequence.getAndSet(token);
            assertEquals((float) (int) old, old);
            return List.of(won ? token : 0, (int)old);
          }));
        }
        int first = 0;
        int[] predecessor = new int[workers + 1];
        int id = 0;
        var returned = new HashSet<Float>();
        for (var future : futures) {
          var result = future.get(15, TimeUnit.SECONDS);
          if (result.get(0) != 0) {
            assertEquals(0, first);
            first = result.get(0);
          }
          predecessor[++id] = result.get(1);
          assertTrue(returned.add(result.get(1).floatValue()));
        }
        assertNotEquals(0, first);
        assertEquals((float) first, winner.get());
        assertTrue(returned.add(sequence.get()));
        assertEquals(java.util.Set.of(0f, 1f, 2f, 3f, 4f), returned);
        int tip = sequence.intValue();
        for (int i = 0; i < workers; i++) {
          assertNotEquals(0, tip);
          tip = predecessor[tip];
        }
        assertEquals(0, tip);
      }
    } finally {
      pool.shutdownNow();
      assertTrue(pool.awaitTermination(10, TimeUnit.SECONDS));
    }
  }
}
