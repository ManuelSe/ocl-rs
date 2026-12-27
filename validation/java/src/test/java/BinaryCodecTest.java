import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.BinaryDecoder;
import com.actelion.research.util.BinaryEncoder;
import java.io.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class BinaryCodecTest {
  private static final boolean PIN = true;
  private static final String NL = System.lineSeparator();

  private static String bits(int value, int width) {
    String s = "0".repeat(32) + Integer.toBinaryString(value);
    return s.substring(s.length() - width);
  }

  // Describe the entire wire image as a bit string before splitting it into text symbols.
  private static String wire(int[] data, int width, int group, int base, int line) {
    var b = new StringBuilder(bits(data.length, 32));
    for (int x : data) b.append(bits(x, width));
    while (b.length() % group != 0) b.append('0');
    var text = new StringBuilder();
    for (int i = 0; i < b.length(); i += group)
      text.append((char) (base + Integer.parseInt(b.substring(i, i + group), 2)));
    if (line < 0) return text.toString();
    var wrapped = new StringBuilder();
    for (int i = 0; i < text.length(); i += line)
      wrapped.append(text, i, Math.min(i + line, text.length())).append(NL);
    return wrapped.toString();
  }

  private static String encode(int[] data, int width, int group, int base, int line)
      throws IOException {
    var sink = new StringWriter();
    try (var writer = new BufferedWriter(sink)) {
      var out = new BinaryEncoder(writer, group, base, line);
      out.initialize(width, data.length);
      for (int x : data) out.write(x);
      out.finish();
      String result = sink.toString();
      writer.write("!");
      writer.flush();
      assertEquals(result + "!", sink.toString());
      return result;
    }
  }

  private static void decode(String text, int[] values, int width, int group, int base)
      throws IOException {
    try (var reader = new BufferedReader(new StringReader(text))) {
      var in = new BinaryDecoder(reader, group, base);
      assertEquals(values.length, in.initialize(width));
      for (int x : values) assertEquals(x, in.read());
    }
  }

  @Test
  void knownVectors() throws IOException {
    assertEquals("@@@@@@" + NL, BinaryEncoder.toString(new int[0], 32));
    assertEquals("@@@@@Rh" + NL, BinaryEncoder.toString(new byte[] {42}, 8));
    assertArrayEquals(new byte[] {42}, BinaryDecoder.toBytes("@@@@@Rh", 8));
    assertArrayEquals(new int[] {42}, BinaryDecoder.toInts(" @@@\r\n@@\tRh", 8));
    assertArrayEquals(new byte[0], BinaryDecoder.toBytes("@@@@@@", 8));
    // The final 2 pad bits belong to the last symbol. The following character stays unread.
    try (var reader = new BufferedReader(new StringReader("@@@@@Rh!"))) {
      var decoder = new BinaryDecoder(reader);
      assertEquals(1, decoder.initialize(8));
      assertEquals(42, decoder.read());
      assertEquals('!', reader.read());
    }
  }

  @Test
  void byteDomain() {
    for (int length : new int[] {0, 1, 2, 3, 54, 55, 56, 57, 256}) {
      byte[] bytes = new byte[length];
      int[] unsigned = new int[length];
      for (int i = 0; i < length; i++) {
        bytes[i] = (byte) i;
        unsigned[i] = i;
      }
      var text = wire(unsigned, 8, 6, 64, 80);
      assertEquals(text, BinaryEncoder.toString(bytes, 8));
      assertArrayEquals(bytes, BinaryDecoder.toBytes(text, 8));
      assertArrayEquals(unsigned, BinaryDecoder.toInts(text, 8));
    }
  }

  @Test
  void integerWidths() throws IOException {
    var rnd = new Random(75);
    for (int width = 1; width <= 32; width++) {
      int mask = width == 32 ? Integer.MAX_VALUE : (int) ((1L << width) - 1);
      int[] values = new int[37];
      values[1] = mask;
      for (int i = 2; i < values.length; i++) values[i] = rnd.nextInt() & mask;
      String text = wire(values, width, 6, 64, 80);
      assertEquals(text, BinaryEncoder.toString(values, width));
      assertArrayEquals(values, BinaryDecoder.toInts(text, width));
      for (int group : new int[] {1, 4, 5, 6, 7, 8})
        for (int line : new int[] {-1, 1, 7, 8, 80}) {
          var expected = wire(values, width, group, 65, line);
          assertEquals(expected, encode(values, width, group, 65, line));
          decode(expected, values, width, group, 65);
        }
    }
  }

  @Test
  void signedWord() throws IOException {
    String canonical = "@@@@@_" + "\u007f".repeat(4) + "|" + NL;
    assertEquals(canonical, wire(new int[] {-1}, 32, 6, 64, 80));
    assertArrayEquals(new int[] {-1}, BinaryDecoder.toInts(canonical, 32));
    assertEquals(
        PIN ? canonical.replace('_', '?') : canonical, BinaryEncoder.toString(new int[] {-1}, 32));
    int[] values = {Integer.MIN_VALUE, -1, Integer.MAX_VALUE, 0, -2, 0x80000001, 0x12345678};
    for (int group : new int[] {1, 4, 5, 6, 7, 8}) {
      String expected = wire(values, 32, group, 65, -1);
      decode(expected, values, 32, group, 65);
      String actual = encode(values, 32, group, 65, -1);
      if (PIN)
        assertEquals((char) (65 - (1 << (group - 32 % group - 1))), actual.charAt(32 / group));
      else assertEquals(expected, actual);
    }
  }

  private static class RepeatEnd extends IOException {}

  private static class Guard extends BufferedReader {
    int endCount;

    Guard(String text) {
      super(new StringReader(text));
    }

    @Override
    public int read() throws IOException {
      int ch = super.read();
      if (ch == -1 && ++endCount > 1) throw new RepeatEnd();
      return ch;
    }
  }

  @Test
  void truncated() throws IOException {
    // A second EOF read is trapped so the unmodified implementation cannot spin in the suite.
    String word = "@@@@@Rh";
    for (int n = 0; n < word.length(); n++)
      try (var reader = new Guard(word.substring(0, n) + " \r\n")) {
        var decoder = new BinaryDecoder(reader);
        boolean payload = n == 6;
        if (payload) assertEquals(1, decoder.initialize(8));
        var failure =
            assertThrows(
                IOException.class,
                () -> {
                  if (payload) decoder.read();
                  else decoder.initialize(8);
                });
        assertEquals(PIN ? RepeatEnd.class : EOFException.class, failure.getClass());
        assertEquals(PIN ? 2 : 1, reader.endCount);
      }
  }

  @Test
  void ioFailures() throws IOException {
    IOException sentinel = new IOException("test reader");
    try (var reader =
        new BufferedReader(new StringReader("")) {
          @Override
          public int read() throws IOException {
            throw sentinel;
          }
        }) {
      var decoder = new BinaryDecoder(reader);
      assertSame(sentinel, assertThrows(IOException.class, () -> decoder.initialize(8)));
    }
    try (var writer =
        new BufferedWriter(new StringWriter()) {
          @Override
          public void write(int c) throws IOException {
            throw sentinel;
          }
        }) {
      var encoder = new BinaryEncoder(writer);
      assertSame(sentinel, assertThrows(IOException.class, () -> encoder.initialize(8, 1)));
    }
  }
}
