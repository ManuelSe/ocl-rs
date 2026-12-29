import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.*;
import com.actelion.research.util.datamodel.IdentifiedObject;
import java.util.*;
import java.util.concurrent.*;
import org.junit.jupiter.api.Test;

class PipeDeliveryTest {
  private static final boolean PIN = true;

  static class End extends Pipeline<Integer> {
    int polls;

    public Integer pollData() {
      if (++polls > 1) throw new AssertionError("poll after final empty read");
      Integer value = super.pollData();
      setAllDataIn();
      return value;
    }
  }

  static class Competing extends Pipeline<Integer> {
    Integer taken;

    public Integer pollData() {
      if (taken == null) taken = super.poll();
      return super.pollData();
    }
  }

  @Test
  void completion() {
    End end = new End();
    if (PIN)
      assertEquals(
          "poll after final empty read", assertThrows(AssertionError.class, end::get).getMessage());
    else assertNull(end.get());
    assertTrue(end.wereAllDataFetched());
    assertEquals(0, end.getPolled());
    assertNull(end.get());
  }

  @Test
  void lastItem() {
    var q = new Competing();
    q.addData(23);
    q.setAllDataIn(true);
    var rows = q.pollAll();
    assertEquals(23, q.taken);
    assertEquals(1, q.getPolled());
    if (PIN) assertEquals(Collections.singletonList(null), rows);
    else assertTrue(rows.isEmpty());
  }

  @Test
  @org.junit.jupiter.api.parallel.ResourceLock(org.junit.jupiter.api.parallel.Resources.SYSTEM_ERR)
  void interrupted() throws Exception {
    for (boolean all : new boolean[] {true, false}) {
      var b = new BlockingPipe<>(List.of(7, 11));
      var err = System.err;
      var bytes = new java.io.ByteArrayOutputStream();
      List<Integer> result;
      boolean flagged;
      try (var capture = new java.io.PrintStream(bytes)) {
        System.setErr(capture);
        Thread.currentThread().interrupt();
        result = all ? b.pollAll() : b.pollBatch(2);
      } finally {
        flagged = Thread.interrupted();
        System.setErr(err);
      }
      assertEquals(!PIN, flagged);
      assertEquals(PIN, bytes.toString().contains("InterruptedException"));
      if (PIN) {
        assertEquals(all ? Arrays.asList(null, 7, 11) : Arrays.asList(null, 7), result);
        assertEquals(all ? List.of() : List.of(11), b.pollAll());
      } else {
        assertTrue(result.isEmpty());
        assertEquals(List.of(7, 11), b.pollAll());
      }
      assertEquals(2, b.getPolled());
    }
  }

  @Test
  void nonBlocking() {
    var q = new Pipeline<Integer>();
    IPipeline<Integer> api = q;
    assertFalse(api.isAllDataIn());
    assertFalse(api.wereAllDataFetched());
    assertThrows(RuntimeException.class, q::pollAll);
    q.addData(5);
    q.addData(List.of(7, 11, 13, 17, 19));
    api.setAllDataIn(true);
    assertEquals(6, q.getAdded());
    assertEquals(5, q.get());
    assertEquals(7, q.poll());
    assertEquals(11, q.pollData());
    assertEquals(3, q.getPolled());
    assertEquals(3, q.sizePipe());
    assertEquals(List.of(13, 17), q.pollBatchWithWait(2));
    assertEquals(List.of(19), q.pollAllWithWait());
    assertNull(q.get());
    assertNull(q.poll());
    assertEquals(0, q.sizePipe());
    assertTrue(q.isEmpty());
    assertTrue(api.wereAllDataFetched());
    q.reset();
    assertFalse(q.isAllDataIn());
    assertEquals(0, q.getPolled());
    q.addData(4);
    q.clear();
    assertTrue(q.isEmpty());
    assertEquals(1, q.getAdded());
    q.reset();
    assertEquals(0, q.sizePipe());
    var full = new Pipeline<>(List.of(2, 3, 5));
    assertEquals(List.of(2, 3, 5), full.pollAll());
  }

  @Test
  void bounded() throws Exception {
    for (var b : List.of(new BlockingPipe<Integer>(), new BlockingPipe<Integer>(3))) {
      b.setTimeOut(0, TimeUnit.MILLISECONDS);
      assertNull(b.poll());
      b.put(1);
      b.put(2);
      b.put(3);
      b.setAllDataIn();
      assertThrows(RuntimeException.class, () -> b.put(4));
      assertEquals(3, b.getAdded());
      assertEquals(3, b.sizePipe());
      assertEquals(1, b.get());
      assertEquals(2, b.poll());
      assertEquals(List.of(3), b.pollBatch(8));
      assertEquals(3, b.getPolled());
      assertTrue(b.wereAllDataFetched());
      assertNull(b.get());
      b.reset();
      assertEquals(0, b.sizePipe());
      assertFalse(b.isAllDataIn());
      b.put(1);
      b.clear();
      assertTrue(b.isEmpty());
      assertEquals(1, b.getAdded());
      b.setAllDataIn(true);
      assertEquals(List.of(), b.pollAll());
    }
  }

  @Test
  void longOrder() {
    var byId = IdentifiedObject.getComparatorId();
    long[] values = {Long.MIN_VALUE, -1, 0, 1, 1L << 34, Long.MAX_VALUE};
    for (long left : values)
      for (long right : values) {
        var x = new IdentifiedObject<>("C", left);
        var y = new IdentifiedObject<>("N", right);
        assertEquals(Long.compare(left, right), Integer.signum(byId.compare(x, y)));
        assertEquals(Long.compare(left, right), Integer.signum(x.compareTo(y)));
      }
  }
}
