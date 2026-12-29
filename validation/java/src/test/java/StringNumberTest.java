import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.statistics.median.*;
import com.actelion.research.util.StringFunctions;
import java.text.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.ResourceLock;
import org.junit.jupiter.api.parallel.Resources;

class StringNumberTest {
  @Test
  void numbers() {
    double[] d = StringFunctions.parse2Double("-0.0, 2.5e-3, +4, NaN, Infinity", ",\\s*");
    assertEquals(5, d.length);
    assertEquals(Long.MIN_VALUE, Double.doubleToRawLongBits(d[0]));
    assertEquals(.0025, d[1]);
    assertEquals(4, d[2]);
    assertTrue(Double.isNaN(d[3]));
    assertEquals(Double.POSITIVE_INFINITY, d[4]);
    int[] limits = {Integer.MIN_VALUE, 0, 17, Integer.MAX_VALUE};
    assertArrayEquals(limits, StringFunctions.parse2Int("-2147483648|0|+17|2147483647|", "\\|"));
    assertThrows(NumberFormatException.class, () -> StringFunctions.parse2Int("2147483648", ","));
    assertThrows(NumberFormatException.class, () -> StringFunctions.parse2Int("1,,3", ","));
    assertThrows(NumberFormatException.class, () -> StringFunctions.parse2Double("1;2.5x", ";"));
    String line = StringFunctions.toString(limits, ";");
    assertEquals("-2147483648;0;17;2147483647", line);
    assertArrayEquals(limits, StringFunctions.parse2Int(line, ";"));
  }

  @Test
  void matrix() {
    int[][] expected = {{0, 1, 0}, {1, 0, 2}, {0, 2, 0}};
    String text = "[0,1,0][1,0,2][0,2,0]";
    assertArrayEquals(expected, StringFunctions.getMatrixFromString(text, ","));
    assertEquals(text, StringFunctions.toString(expected, ","));
    assertEquals("0 1 0\n1 0 2\n0 2 0", StringFunctions.toStringFormatted(expected, " "));
    var ragged = new int[][] {{-1, 2}, {}, {3}};
    assertEquals("[-1|2][][3]", StringFunctions.toString(ragged, "|"));
    assertArrayEquals(ragged, StringFunctions.getMatrixFromString("[-1|2][][3]", "|"));
    assertEquals(0, StringFunctions.getMatrixFromString("no rows", ",").length);
    assertThrows(
        NumberFormatException.class, () -> StringFunctions.getMatrixFromString("[1,C]", ","));
    assertEquals(
        "C\tO\nN\tS", StringFunctions.toStringTabNL(new String[][] {{"C", "O"}, {"N", "S"}}));
  }

  @Test
  void formattedMatrixObservation() {
    assertEquals(
        "1 1,10\n20,2 2", StringFunctions.toStringFormatted(new int[][] {{1, 10}, {20, 2}}, ","));
    assertThrows(
        ArrayIndexOutOfBoundsException.class,
        () -> StringFunctions.toStringFormatted(new int[][] {{1}, {2}}, ","));
  }

  @Test
  @ResourceLock(Resources.LOCALE)
  void decimalPresentation() {
    Locale old = Locale.getDefault(Locale.Category.FORMAT);
    try {
      for (Locale locale : List.of(Locale.US, Locale.GERMANY)) {
        Locale.setDefault(Locale.Category.FORMAT, locale);
        String sep = locale.equals(Locale.US) ? "." : ",";
        var nf = StringFunctions.getDecimalFormat(2);
        assertEquals("1" + sep + "50", nf.format(1.5));
        assertEquals("3", StringFunctions.getDecimalFormat(0).format(3));
        String plain = "1" + sep + "50; -2" + sep + "25";
        double[] d = {1.5, -2.25};
        assertEquals(plain, StringFunctions.toString(d, nf));
        assertEquals(plain, StringFunctions.toString(new float[] {1.5f, -2.25f}, nf));
        assertEquals(plain, StringFunctions.toString(List.of(1.5, -2.25), nf));
        assertEquals("  1" + sep + "50;  -2" + sep + "25", StringFunctions.toString(d, nf, 6));
        assertEquals("1" + sep + "500; -2" + sep + "250", StringFunctions.toString(d));
        assertEquals("-2-25", StringFunctions.toStringFileNameCompatible(-2.25));
      }
    } finally {
      Locale.setDefault(Locale.Category.FORMAT, old);
    }
  }

  @Test
  void medianTable() {
    assertEquals("  42", StringFunctions.format2DefinedLengthLeading("42", 4));
    assertEquals("Id  ", StringFunctions.format2DefinedLengthTrailing("Id", 4));
    assertEquals("123", StringFunctions.format2DefinedLengthLeading("123", 1));
    assertEquals("123", StringFunctions.format2DefinedLengthTrailing("123", 1));
    String table =
        String.format(
            Locale.ROOT,
            "%-15s%7d\n%-15s%7.2f\n%-15s%7.2f\n%-15s%7.2f\n%-15s%7d",
            "Id",
            42,
            "Upper quartile",
            3.25,
            "Median",
            1.5,
            "Lower quartile",
            .5,
            "Size",
            11);
    assertEquals(
        table, ModelMedianDouble.toString(List.of(new ModelMedianDouble(.5, 1.5, 3.25, 42, 11))));
    assertEquals(
        table, ModelMedianFloat.toString(List.of(new ModelMedianFloat(.5f, 1.5f, 3.25f, 42, 11))));
  }

  @Test
  void fieldLists() {
    List<Integer> v = List.of(-1, 0, 42);
    assertEquals("-1; 0; 42", StringFunctions.toStringInt(v));
    assertEquals("-1,0,42", StringFunctions.toStringInt(v, ","));
    assertEquals("-1|0|42", StringFunctions.toStringInteger(v, "|"));
    assertEquals("4294967296;0", StringFunctions.toStringLong(List.of(1L << 32, 0L), ";"));
    assertEquals("CA CB", StringFunctions.toString(List.of("CA", "CB")));
    assertEquals("|CB", StringFunctions.toString(List.of("", "CB"), "|"));
    assertEquals("CA|CB", StringFunctions.toString(new String[] {"CA", "CB"}, "|"));
    assertEquals("101", StringFunctions.toString(new boolean[] {true, false, true}));
    assertEquals(
        "10\n01\n", StringFunctions.toString(new boolean[][] {{true, false}, {false, true}}));
  }

  @Test
  void byteAndBitOrder() {
    byte[] data = {-128, 0, 1, 127};
    assertEquals("-128; 0; 1; 127", StringFunctions.toString(data));
    assertEquals("-128 0 1 127", StringFunctions.toStringShort(data));
    assertTrue(StringFunctions.equal(null, null));
    assertFalse(StringFunctions.equal(new byte[0], null));
    assertFalse(StringFunctions.equal(null, new byte[0]));
    assertTrue(StringFunctions.equal(data, data.clone()));
    assertFalse(StringFunctions.equal(new byte[] {65}, new byte[] {66}));
    String intMask = "1 " + "0 ".repeat(30) + "1";
    String longMask = "1 " + "0 ".repeat(62) + "1";
    assertEquals(intMask, StringFunctions.toStringBinary(Integer.MIN_VALUE | 1));
    assertEquals(longMask, StringFunctions.toStringBinary(Long.MIN_VALUE | 1));
    assertEquals(
        longMask + " " + "1 ".repeat(63) + "1",
        StringFunctions.toStringBinary(new long[] {Long.MIN_VALUE | 1, -1}));
    assertEquals("00417fff", StringFunctions.toStringHex("\0A\u007f\u00ff"));
    assertEquals("\0A\u007f\u00ff", StringFunctions.hex2String("00417FFF"));
    assertThrows(NumberFormatException.class, () -> StringFunctions.hex2String("XX"));
  }

  @Test
  void trace() {
    Exception e = new NumberFormatException("bad count");
    e.setStackTrace(new StackTraceElement[0]);
    String line = "java.lang.NumberFormatException: bad count" + System.lineSeparator();
    assertEquals(line, StringFunctions.toString(e));
    assertEquals(line, StringFunctions.toString((Throwable) e));
    assertEquals(line, StringFunctions.toStringStackTrace(e));
  }
}
