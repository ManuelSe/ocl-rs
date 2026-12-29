import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.descriptor.flexophore.calculator.IntQueue;
import org.junit.jupiter.api.Test;

class FlexophoreQueueTest {
  private static final boolean PIN = true;

  @Test
  void peekPosition() {
    var a = new IntQueue();
    var b = new com.actelion.research.util.IntQueue();
    for (int j : new int[] {7, 11, 17}) {
      a.push(j);
      b.push(j);
    }
    assertEquals(7, a.peek());
    assertEquals(7, b.peek());
    assertEquals(PIN ? 1 : 0, a.getBegin());
    assertEquals(PIN ? 1 : 0, b.getBegin());
    assertEquals(PIN ? 2 : 3, a.getSize());
    assertEquals(PIN ? 2 : 3, b.getSize());
    assertEquals(PIN ? 11 : 7, a.peek());
    assertEquals(PIN ? 11 : 7, b.peek());
    assertEquals(PIN ? 17 : 7, a.pop());
    assertEquals(PIN ? 17 : 7, b.pop());
    assertEquals(PIN, a.isEmpty());
    assertEquals(PIN, b.isEmpty());
  }

  @Test
  void growth() {
    var a = new IntQueue(1);
    var b = new com.actelion.research.util.IntQueue(1);
    for (int pass = 0; pass < 2; pass++) {
      assertTrue(a.isEmpty());
      assertTrue(b.isEmpty());
      for (int i = 0; i < 257; i++) {
        a.push(2 * i - 13);
        b.push(2 * i - 13);
      }
      assertEquals(257, a.getEnd());
      assertEquals(257, b.getEnd());
      for (int i = 0; i < 257; i++) {
        int v = 2 * i - 13;
        assertEquals(i, a.getBegin());
        assertEquals(i, b.getBegin());
        assertEquals(i, a.indexOf(v));
        assertEquals(i, b.indexOf(v));
        assertEquals(v, a.get(i));
        assertEquals(v, b.get(i));
        assertEquals(v, a.pop());
        assertEquals(v, b.pop());
      }
      assertEquals(-1, a.indexOf(44));
      assertEquals(-1, b.indexOf(44));
      a.clear();
      b.clear();
      assertEquals(0, a.getEnd());
      assertEquals(0, b.getEnd());
    }
  }
}
