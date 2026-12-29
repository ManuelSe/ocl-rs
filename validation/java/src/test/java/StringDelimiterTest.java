import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.descriptor.flexophore.MolDistHist;
import com.actelion.research.util.StringFunctions;
import java.awt.Point;
import java.util.*;
import org.junit.jupiter.api.Test;

class StringDelimiterTest {
  private static final boolean PIN = true;

  @Test
  void compactDescriptor() {
    String nodes = "[(390*2,392) (391)]";
    byte[] bins = new byte[80];
    bins[0] = 12;
    bins[31] = 60;
    bins[79] = 28;
    String text = nodes + Arrays.toString(bins);
    assertEquals(11, StringFunctions.nextClosing(text, 0, '(', ')'));
    assertEquals(17, StringFunctions.nextClosing(text, 12, '(', ')'));
    assertEquals(nodes.length() - 1, StringFunctions.nextClosingBracket(text, 0));
    int start = text.indexOf("][");
    assertEquals(text.length() - 1, StringFunctions.nextClosingBracket(text, start));
    var counts = StringFunctions.match(text.substring(start), "[0-9]+");
    assertEquals(80, counts.size());
    assertEquals(new Point(2, 4), counts.get(0));
    int sum = 0;
    for (int i = 0; i < 80; i++) {
      Point p = counts.get(i);
      int value = Integer.parseInt(text.substring(start + p.x, start + p.y));
      assertEquals(bins[i], value);
      sum += value;
    }
    assertEquals(100, sum);
    var mol = MolDistHist.read(text);
    assertEquals(nodes, mol.toStringNodes());
    assertArrayEquals(bins, mol.getDistHist(0, 1));
    assertEquals(text, mol.toString());
    assertEquals("[(390)]", MolDistHist.read("[(390)]").toString());
    assertThrows(RuntimeException.class, () -> MolDistHist.read("[(390]"));
    assertThrows(RuntimeException.class, () -> MolDistHist.read(nodes + "[1, 2]"));
  }

  @Test
  void matchedDelimiters() {
    assertEquals(8, StringFunctions.nextClosingBracket("a[b[c]de]fg", 0));
    assertEquals(5, StringFunctions.nextClosingBracket("a[b[c]de]fg", 2));
    assertEquals(-1, StringFunctions.nextClosingBracket("a[b[c]", 0));
    assertEquals(-1, StringFunctions.nextClosing("open", 0, '(', ')'));
    String s = "<id>101</id><id>203</id>";
    assertEquals("101", StringFunctions.getString(s, "<id>", "</id>"));
    assertEquals("203", StringFunctions.getString(s, "<id>", "</id>", 1));
    assertEquals("", StringFunctions.getString(s, "<id>", "</id>", s.length()));
    assertEquals("", StringFunctions.getString("<id>missing", "<id>", "</id>"));
    assertEquals("", StringFunctions.getString("<id></id>", "<id>", "</id>"));
    assertEquals("", StringFunctions.getString("Aspirin</id>", "<id>", "</id>", 0));
  }

  @Test
  void absentOpener() {
    assertEquals(PIN ? 3 : -1, StringFunctions.nextClosing("390)", 0, '(', ')'));
    assertEquals(PIN ? 1 : -1, StringFunctions.nextClosingBracket("x]tail", 3));
    assertEquals(-1, StringFunctions.nextClosingBracket("[C]", 3));
    for (String s : List.of("390)", "390*2,392)", ")")) {
      if (PIN) assertEquals("[(" + s + "]", MolDistHist.read(s).toString());
      else {
        RuntimeException e = assertThrows(RuntimeException.class, () -> MolDistHist.read(s));
        assertTrue(e.getMessage().contains("Error for MolDistHist"));
      }
    }
  }

  @Test
  void tagBounds() {
    assertEquals(PIN ? "irin" : "", StringFunctions.getString("Aspirin</id>", "<id>", "</id>"));
    String prefix = "</id><id>203</id>";
    String quotes = "x=\"ATP\"";
    if (PIN) {
      assertThrows(
          StringIndexOutOfBoundsException.class,
          () -> StringFunctions.getString(prefix, "<id>", "</id>"));
      assertThrows(
          StringIndexOutOfBoundsException.class,
          () -> StringFunctions.getString(quotes, "\"", "\""));
      assertThrows(
          StringIndexOutOfBoundsException.class,
          () -> StringFunctions.getString(quotes, "\"", "\"", 1));
    } else {
      assertEquals("203", StringFunctions.getString(prefix, "<id>", "</id>"));
      assertEquals("ATP", StringFunctions.getString(quotes, "\"", "\""));
      assertEquals("ATP", StringFunctions.getString(quotes, "\"", "\"", 1));
    }
  }

  @Test
  void shortBracketSequences() {
    // Build all matching pairs before looking up any offset. The legacy scan
    // falls back to the first unmatched closer when no opener remains.
    for (int n = 0, limit = 1; n <= 6; n++, limit *= 3) {
      for (int code = 0; code < limit; code++) {
        StringBuilder text = new StringBuilder();
        int[] pair = new int[n];
        Arrays.fill(pair, -1);
        Deque<Integer> stack = new ArrayDeque<>();
        int orphan = -1;
        for (int i = 0, v = code; i < n; i++, v /= 3) {
          char c = "C[]".charAt(v % 3);
          text.append(c);
          if (c == '[') stack.push(i);
          if (c == ']') {
            if (!stack.isEmpty()) pair[stack.pop()] = i;
            else if (orphan < 0) orphan = i;
          }
        }
        String s = text.toString();
        for (int i = 0; i <= n; i++) {
          int first = s.indexOf('[', i);
          int expected = first >= 0 ? pair[first] : PIN ? orphan : -1;
          assertEquals(expected, StringFunctions.nextClosingBracket(s, i), s + " from " + i);
        }
      }
    }
  }
}
