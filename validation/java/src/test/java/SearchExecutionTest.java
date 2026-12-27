import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.ProgressController;
import com.actelion.research.chem.*;
import com.actelion.research.chem.reaction.*;
import java.lang.reflect.Proxy;
import java.util.*;
import java.util.concurrent.*;
import java.util.function.IntPredicate;
import java.util.function.Supplier;
import org.junit.jupiter.api.Test;

class SearchExecutionTest {
  private static final boolean PIN = true;

  private static final class Scan {
    final Queue<Integer> progress = new ConcurrentLinkedQueue<>();
    final Queue<String> starts = new ConcurrentLinkedQueue<>();
    final Set<String> active = ConcurrentHashMap.newKeySet();
    final int count;
    final int[] rows;
    final Supplier<String> status;
    final String pending;

    <T> T source(Class<T> type) {
      return type.cast(
          Proxy.newProxyInstance(
              type.getClassLoader(),
              new Class<?>[] {type},
              (obj, method, args) ->
                  switch (method.getName()) {
                    case "getRowCount" -> count;
                    case "isSupportedSearchType" -> true;
                    case "threadMustDie" -> false;
                    case "startProgress" -> {
                      starts.add(Arrays.toString(args));
                      yield null;
                    }
                    case "updateProgress" -> {
                      progress.add((int) args[0]);
                      yield null;
                    }
                    default -> throw new AssertionError(method);
                  }));
    }

    boolean qualifies(IntPredicate filter, int row) {
      try {
        active.add(status.get());
      } catch (ArrayIndexOutOfBoundsException e) {
        active.add("index error");
      }
      return filter.test(row);
    }

    Scan(boolean reaction, int n, int cap, IntPredicate filter) {
      count = n;
      var monitor = source(ProgressController.class);
      StructureSearchController controller = row -> qualifies(filter, row);
      if (reaction) {
        var spec =
            new ReactionSearchSpecification(
                ReactionSearchSpecification.TYPE_NO_REACTION, null, null, null, null);
        var rs =
            new ReactionSearch(spec, source(ReactionSearchDataSource.class), controller, monitor);
        rs.setMatchLimit(0, cap);
        status = rs::getCompletionStatus;
        pending = status.get();
        rows = rs.start();
      } else {
        var spec =
            new StructureSearchSpecification(
                StructureSearchSpecification.TYPE_NO_STRUCTURE, null, null, null, 0);
        var ss =
            new StructureSearch(
                spec, source(StructureSearchDataSource.class), controller, monitor, null);
        ss.setMatchLimit(0, cap);
        status = ss::getCompletionStatus;
        pending = status.get();
        rows = ss.start();
      }
      Arrays.sort(rows);
    }
  }

  @Test
  void matchLimit() {
    for (boolean rx : new boolean[] {false, true}) {
      for (int n : new int[] {2, 9}) {
        var scan = new Scan(rx, n, n - 1, i -> true);
        assertEquals(PIN ? n : n - 1, scan.rows.length);
        assertEquals(PIN ? "successful" : "count limit hit", scan.status.get());
        assertEquals(scan.rows.length, Arrays.stream(scan.rows).distinct().count());
        assertTrue(Arrays.stream(scan.rows).allMatch(i -> i >= 0 && i < n));
      }
    }
  }

  @Test
  void filtered() {
    for (boolean rx : new boolean[] {false, true}) {
      for (int cap : new int[] {0, 3, 4}) {
        var scan = new Scan(rx, 9, cap, i -> i % 3 == 1);
        assertArrayEquals(new int[] {1, 4, 7}, scan.rows);
        assertEquals("successful", scan.status.get());
      }
    }
  }

  @Test
  void progressUnits() {
    for (boolean rx : new boolean[] {false, true}) {
      for (int n : new int[] {1024, 2048, 2100}) {
        var scan = new Scan(rx, n, 0, i -> false);
        assertEquals(
            PIN
                ? List.of()
                : List.of("[Searching " + (rx ? "reactions" : "structures") + ", 0, " + n + "]"),
            List.copyOf(scan.starts));
        List<Integer> expected = new ArrayList<>();
        for (int row = 1023; row < n; row += 1024) expected.add((PIN ? 0 : n) - row);
        Collections.sort(expected);
        assertEquals(expected, scan.progress.stream().sorted().toList());
        assertEquals(0, scan.rows.length);
      }
    }
  }

  @Test
  void smallScans() {
    for (boolean rx : new boolean[] {false, true}) {
      for (int n : new int[] {0, 1, 1023}) {
        var scan = new Scan(rx, n, 0, i -> true);
        assertTrue(scan.progress.isEmpty() && scan.starts.isEmpty());
        assertEquals(n, scan.rows.length);
      }
    }
  }

  @Test
  void activeStatus() {
    for (boolean rx : new boolean[] {false, true}) {
      var scan = new Scan(rx, 16, 0, i -> true);
      assertEquals(Set.of(PIN ? "index error" : "running"), scan.active);
      assertEquals(16, scan.rows.length);
    }
  }

  @Test
  void statusEndpoints() {
    for (boolean rx : new boolean[] {false, true}) {
      var scan = new Scan(rx, 16, 0, i -> false);
      assertEquals("not started", scan.pending);
      assertEquals("successful", scan.status.get());
      assertEquals(0, scan.rows.length);
    }
  }
}
