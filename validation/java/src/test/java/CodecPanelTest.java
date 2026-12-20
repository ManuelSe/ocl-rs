import static java.nio.charset.StandardCharsets.US_ASCII;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.descriptor.DescriptorEncoder;
import com.actelion.research.chem.descriptor.DescriptorHandlerFunctionalGroups;
import java.util.Arrays;
import java.util.Random;
import org.junit.jupiter.api.Test;

class CodecPanelTest {
  private static final String CODE =
      "0123456789@ABCDEFGHIJKLMNOPQRSTUVWXYZ_abcdefghijklmnopqrstuvwxyz";
  private static final String ZERO = "!#$%&()*+,-./";
  private static final String ONES = ":;<=>?[]^{|}~";

  private static String bits(int n, int width) {
    if (width == 0) {
      assertEquals(0, n);
      return "";
    }
    String raw = Integer.toBinaryString(n);
    return "0".repeat(width - raw.length()) + raw;
  }

  private static String letters(String bits) {
    var out = new StringBuilder();
    bits += "0".repeat((6 - bits.length() % 6) % 6);
    for (int i = 0; i < bits.length(); i += 6)
      out.append(CODE.charAt(Integer.parseInt(bits.substring(i, i + 6), 2)));
    return out.toString();
  }

  private static String compressed(String bits) {
    String raw = letters(bits);
    // Longest replacement first. No replacement contains a data symbol.
    for (int n = 14; n >= 2; n--) {
      raw =
          raw.replace("0".repeat(n), ZERO.substring(n - 2, n - 1))
              .replace("z".repeat(n), ONES.substring(n - 2, n - 1));
    }
    return raw;
  }

  @Test
  void runLengthsAndPadding() {
    var codec = new DescriptorEncoder();
    for (int n = 1; n <= 64; n++) {
      for (byte b : new byte[] {0, 1, 31, 32, 62, 63}) {
        var bins = new byte[n];
        Arrays.fill(bins, b);
        var expected = compressed(bits(b, 6).repeat(n));
        assertArrayEquals(expected.getBytes(US_ASCII), codec.encodeCounts(bins));
        assertArrayEquals(bins, codec.decodeCounts(expected));
        assertArrayEquals(bins, codec.decodeCounts(expected.getBytes(US_ASCII)));
      }
      int[] words = new int[n];
      StringBuilder binary = new StringBuilder();
      for (int i = 0; i < n; i++) {
        words[i] =
            switch (i % 5) {
              case 0 -> 0;
              case 1 -> -1;
              case 2 -> Integer.MIN_VALUE;
              case 3 -> Integer.MAX_VALUE;
              default -> 0x76543210;
            };
        binary.append(bits(words[i], 32));
      }
      String expected = compressed(binary.toString());
      var data = expected.getBytes(US_ASCII);
      assertArrayEquals(data, codec.encode(words));
      assertArrayEquals(words, codec.decode(expected));
      assertArrayEquals(words, codec.decode(data));
      if (n % 2 == 0) {
        long[] wide = new long[n / 2];
        for (int j = 0; j < wide.length; j++)
          wide[j] = ((long) words[2 * j] << 32) | Integer.toUnsignedLong(words[2 * j + 1]);
        assertArrayEquals(data, codec.encodeLong(wide));
        assertArrayEquals(wide, codec.decodeLong(expected));
        assertArrayEquals(wide, codec.decodeLong(data));
      }
    }
  }

  private static int width(int x) {
    return x == 0 ? 0 : Integer.toBinaryString(x).length();
  }

  @Test
  void variableWidths() {
    var codec = new DescriptorEncoder();
    // Count and value widths, then the row count and each length and value.
    // 00010 00001 10 01 1 00, followed by one pad bit.
    int[][] tiny = {{1}, {}};
    assertArrayEquals("46N".getBytes(US_ASCII), codec.encodeIntArray2D(tiny));
    assertArrayEquals(tiny, codec.decodeIntArray2D("46N".getBytes(US_ASCII)));
    assertArrayEquals("!".getBytes(US_ASCII), codec.encodeIntArray2D(new int[0][]));
    var random = new Random(12891);
    for (int n = 0; n <= 64; n++) {
      int[] data = new int[n];
      for (int i = 0; i < n; i++)
        data[i] =
            switch (i % 4) {
              case 0 -> 0;
              case 1 -> 1 << ((i + n) % 31);
              case 2 -> (int) ((1L << ((i + n) % 32)) - 1);
              default -> random.nextInt(Integer.MAX_VALUE);
            };
      int w = width(n);
      int b = width(width(Arrays.stream(data).max().orElse(0)));
      var packed = new StringBuilder("0").append(bits(w, 5)).append(bits(n, w)).append(bits(b, 3));
      for (int x : data) packed.append(bits(width(x), b)).append(bits(x, width(x)));
      var expected = compressed(packed.toString());
      assertArrayEquals(expected.getBytes(US_ASCII), codec.encodeIntArray(data));
      assertArrayEquals(data, codec.decodeIntArray(expected));
      assertArrayEquals(data, codec.decodeIntArray(expected.getBytes(US_ASCII)));
      int[][] rows = {data, {}, new int[] {1, Integer.MAX_VALUE}, data};
      checkRows(codec, rows);
      checkRows(codec, new int[][] {data, {}, {0}});
    }
    assertNull(codec.decodeIntArray((String) null));
  }

  private static void checkRows(DescriptorEncoder codec, int[][] rows) {
    int longest = rows.length, largest = 0;
    for (int[] row : rows) {
      longest = Math.max(longest, row.length);
      for (int x : row) largest = Math.max(largest, x);
    }
    int c = width(longest), v = width(largest);
    var wire = new StringBuilder(bits(c, 5)).append(bits(v, 5)).append(bits(rows.length, c));
    for (int[] row : rows) {
      wire.append(bits(row.length, c));
      for (int x : row) wire.append(bits(x, v));
    }
    byte[] expected = compressed(wire.toString()).getBytes(US_ASCII);
    assertArrayEquals(expected, codec.encodeIntArray2D(rows));
    assertArrayEquals(rows, codec.decodeIntArray2D(expected));
  }

  @Test
  void pairHeader() {
    var codec = new DescriptorEncoder();
    for (int idWidth = 0; idWidth <= 15; idWidth++)
      for (int countWidth = 1; countWidth <= 15; countWidth++) {
        int id = (1 << idWidth) - 1, count = (1 << countWidth) - 1;
        int[][] pairs = {{0, 1}, {id, count}};
        int pad = (6 - (11 + 2 * (idWidth + countWidth)) % 6) % 6;
        String expected =
            letters(
                bits(pad, 3)
                    + bits(idWidth, 4)
                    + bits(countWidth, 4)
                    + bits(0, idWidth)
                    + bits(1, countWidth)
                    + bits(id, idWidth)
                    + bits(count, countWidth));
        assertArrayEquals(expected.getBytes(US_ASCII), codec.encodePairs(pairs));
        assertArrayEquals(pairs, codec.decodePairs(expected));
        assertArrayEquals(pairs, codec.decodePairs(expected.getBytes(US_ASCII)));
      }
    var group = new DescriptorHandlerFunctionalGroups();
    int[][] empty = new int[0][2], failed = {{1, 0}};
    assertFalse(group.calculationFailed(empty));
    assertTrue(group.calculationFailed(failed));
    assertNotEquals(group.encode(empty), group.encode(failed));
    assertArrayEquals(empty, group.decode(group.encode(empty)));
    assertTrue(group.calculationFailed(group.decode(group.encode(failed))));
    assertEquals(1f, group.getSimilarity(empty, empty));
    assertEquals(0f, group.getSimilarity(empty, new int[][] {{1, 1}}));
  }
}
