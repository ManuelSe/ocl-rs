import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.io.BufferedReaderHelper;
import java.io.*;
import org.junit.jupiter.api.Test;

class LineFindTest {
  private static final boolean PIN = true;

  private static BufferedReader input(String s) {
    return new BufferedReader(new StringReader(s));
  }

  @Test
  void empty() {
    Class<? extends Exception> error =
        PIN ? NullPointerException.class : NoSuchFieldException.class;
    assertThrowsExactly(
        error, () -> BufferedReaderHelper.skipUntilLineMatchesRegEx(input(""), "END"));
    for (int n : new int[] {0, 1, 10, 10000})
      assertThrowsExactly(
          error, () -> BufferedReaderHelper.skipUntilLineMatchesRegEx(input(""), ".*", n));
  }

  @Test
  void controls() throws Exception {
    var r = input("BEGIN\nEND extra\nEND\nnext");
    BufferedReaderHelper.skipUntilLineMatchesRegEx(r, "END");
    assertEquals("next", r.readLine());
    for (int limit = 0; limit < 8; limit++) {
      var good = input("a\n".repeat(limit + 1) + "END\nnext");
      assertEquals("END", BufferedReaderHelper.skipUntilLineMatchesRegEx(good, "END", limit));
      assertEquals("next", good.readLine());
      var late = input("a\n".repeat(limit + 2) + "END\n");
      int n = limit;
      assertThrowsExactly(
          NoSuchFieldException.class,
          () -> BufferedReaderHelper.skipUntilLineMatchesRegEx(late, "END", n));
      assertEquals("END", late.readLine());
    }
    assertEquals("", BufferedReaderHelper.skipUntilLineMatchesRegEx(input("\n"), ".*", 0));
    assertThrowsExactly(
        NoSuchFieldException.class,
        () -> BufferedReaderHelper.skipUntilLineMatchesRegEx(input("a"), "END"));
    var closed = input("END");
    closed.close();
    assertThrowsExactly(
        IOException.class, () -> BufferedReaderHelper.skipUntilLineMatchesRegEx(closed, "END"));
  }
}
