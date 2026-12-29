import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.datamodel.IntVec;
import java.io.*;
import java.nio.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.parallel.ResourceLock;
import org.junit.jupiter.api.parallel.Resources;

@ResourceLock(Resources.LOCALE)
class IntWordsTest {
  private static final boolean PIN = true;
  @TempDir Path dir;

  private static IntVec words(int... data) {
    return new IntVec(data);
  }

  private static String binary(int n) {
    String digits = Integer.toBinaryString(n);
    return "0".repeat(32 - digits.length()) + digits;
  }

  @Test
  void packsBits() {
    for (int size : new int[] {0, 1, 7, 8, 31, 32, 33, 63, 64, 65, 128, 129}) {
      boolean[] flags = new boolean[size];
      int[] bits = new int[size];
      int count = (int) Math.ceil(size / 32.0);
      assertEquals(count, IntVec.getSizeForBits(size));
      int[] raw = new int[count];
      List<Integer> offsets = new ArrayList<>();
      for (int i = 0; i < size; i++)
        if (i == 0 || i == size - 1 || i % 3 == 1) {
          flags[i] = true;
          bits[i] = 1;
          raw[count - 1 - i / 32] |= 1 << (i % 32);
          offsets.add(i);
        }
      IntVec packed = new IntVec(flags);
      assertArrayEquals(raw, packed.get());
      assertArrayEquals(raw, new IntVec(bits, true).get());
      assertArrayEquals(Arrays.copyOf(bits, count * 32), packed.getBitWise());
      assertEquals(offsets, packed.getIndicesBitsSet());
      assertEquals(offsets.size(), packed.getBitsSet());
      assertEquals(count, packed.size());
      assertEquals(count * 4, packed.sizeBytes());
      assertEquals(count * 32, packed.sizeBits());
      assertFalse(packed.isValidBitIndex(count * 32));
    }
    for (int bad : new int[] {-1, 2})
      assertThrows(RuntimeException.class, () -> new IntVec(new int[] {0, bad}, true));
  }

  @Test
  void unpackedFlag() {
    int[] data = {1, 0, 1};
    IntVec v = new IntVec(data, false);
    data[0] = 7;
    assertArrayEquals(PIN ? new int[] {5} : new int[] {1, 0, 1}, v.get());
    int[] other = {-3, 0, 9};
    if (PIN) assertThrows(RuntimeException.class, () -> new IntVec(other, false));
    else assertEquals(new IntVec(other), new IntVec(other, false));
  }

  @Test
  void bitFieldBoundaries() {
    for (int width : new int[] {1, 3, 7, 8, 12, 17, 24, 31, 32}) {
      int[] expected = new int[7];
      int[] packed = new int[(int) Math.ceil(7 * width / 32.0)];
      for (int i = 0; i < 7; i++) {
        int value = (0x89561234 + i * 29) & (int) ((1L << width) - 1);
        expected[i] = value;
        for (int bit = 0; bit < width; bit++)
          if ((value & (1 << bit)) != 0) IntVec.setBit(packed, i * width + bit);
      }
      IntVec v = new IntVec(packed);
      assertArrayEquals(expected, IntVec.extractForGivenResolution(v, 7, width));
      double[] expanded = v.toDoubleBitWise();
      for (int i = 0; i < expanded.length; i++) {
        boolean active =
            (expected.length * width > i && (expected[i / width] & (1 << (i % width))) != 0);
        int index = packed.length - 1 - i / 32;
        assertEquals(active, IntVec.isBitSet(packed, i));
        assertEquals(active, IntVec.isBitSet(packed[index], i % 32));
        assertEquals(active ? 1d : 0d, expanded[index * 32 + i % 32]);
      }
    }
  }

  @Test
  void bitRanges() {
    IntVec a = new IntVec(3);
    a.setBits(30, 36);
    assertArrayEquals(new int[] {3, -1, 0xc0000000}, a.get());
    a.switchBit(32);
    assertFalse(a.isBitSet(32));
    a.switchBit(32);
    assertTrue(a.isBitSet(32));
    a.unsetBit(65);
    a.unsetBit(65);
    assertEquals(35, a.getBitsSet());
    IntVec b = words(6, 1, 0);
    assertArrayEquals(new int[] {7, -1, 0xc0000000}, IntVec.OR(a, b).get());
    assertArrayEquals(new int[] {0, 1, 0}, IntVec.AND(a, b).get());
    assertEquals(IntVec.OR(a, b), IntVec.OR(List.of(b, a, b)));
    a.clear();
    assertTrue(a.allFieldsEquals(0));
    assertFalse(b.allFieldsEquals(0));
  }

  @Test
  void allBits() {
    for (int n : new int[] {0, 1, 2, 17}) {
      int[] data = new int[n];
      Arrays.fill(data, 0x80000000);
      IntVec.setAllBits(data);
      assertEquals(n * (PIN ? 20 : 32), new IntVec(data).getBitsSet());
      for (int word : data) assertEquals(PIN ? 0xfffff : -1, word);
    }
  }

  @Test
  void byteLayouts() {
    int[] raw = {0x8012ff00, 0x334455aa, -1};
    ByteBuffer little = ByteBuffer.allocate(12).order(ByteOrder.LITTLE_ENDIAN);
    ByteBuffer big = ByteBuffer.allocate(12).order(ByteOrder.BIG_ENDIAN);
    for (int n : raw) {
      little.putInt(n);
      big.putInt(n);
      byte[] bytes = ByteBuffer.allocate(4).order(ByteOrder.LITTLE_ENDIAN).putInt(n).array();
      assertArrayEquals(bytes, IntVec.getByteVec(n));
      assertEquals(n, IntVec.getInt(bytes));
    }
    IntVec v = new IntVec(raw);
    assertArrayEquals(little.array(), v.getByteVec());
    assertArrayEquals(little.array(), IntVec.getByteVec(raw));
    int[] lanes = new int[12];
    for (int i = 0; i < lanes.length; i++) {
      lanes[i] = Byte.toUnsignedInt(big.get(i));
      assertEquals(lanes[i], v.getByte(i));
      assertEquals(lanes[i], IntVec.getByte(raw, i));
    }
    assertArrayEquals(lanes, v.getByteWise());
    assertArrayEquals(lanes, v.toIntByteWise());
    assertEquals("128 18 255 0 51 68 85 170 255 255 255 255", v.toStringBytes());
  }

  @Test
  void byteControl() {
    int[] raw = {0, 0};
    IntVec.setBytes(raw, 0x55);
    assertArrayEquals(new int[] {0x55555555, 0x55555555}, raw);
    var v = new IntVec(raw);
    v.setBytes(3, 2, 0xaa);
    assertArrayEquals(new int[] {0x555555aa, 0xaa555555}, v.get());
    assertArrayEquals(
        new int[] {0x005555aa, 0xaa555500}, IntVec.maskByteWise(words(0x80000000, 0xff), v).get());
    for (int index = 0; index < 8; index++)
      for (int value = 0; value < 256; value++) {
        int[] a = raw.clone();
        IntVec.setByte(a, index, value);
        byte[] lanes = new byte[8];
        Arrays.fill(lanes, (byte) 0x55);
        lanes[index] = (byte) value;
        IntBuffer view = ByteBuffer.wrap(lanes).asIntBuffer();
        assertArrayEquals(new int[] {view.get(), view.get()}, a);
        if (value < 255) {
          IntVec.incrementByte(a, index);
          assertEquals(value + 1, IntVec.getByte(a, index));
        }
      }
  }

  @Test
  void signedByte() {
    for (int lane = 0; lane < 4; lane++) {
      int shift = (3 - lane) * 8;
      var v = new IntVec(1);
      v.setByte(lane, (byte) 0x80);
      assertEquals((PIN ? -128 : 128) << shift, v.get(0));
      var diff = IntVec.subtractByteWise(words(0x07050301), words(0x01010102));
      assertEquals(PIN ? -1 : 0x060402ff, diff.get(0));
    }
  }

  @Test
  void incrementCarry() {
    for (int lane = 0; lane < 8; lane++) {
      int[] a = {0x02040608, 0x02040608};
      IntVec.setByte(a, lane, 255);
      IntVec.incrementByte(a, lane);
      for (int i = 0; i < 8; i++) {
        int expected = i == lane ? 0 : 2 * (1 + i % 4);
        if (PIN && lane % 4 != 0 && i == lane - 1) expected++;
        assertEquals(expected, IntVec.getByte(a, i));
      }
    }
  }

  @Test
  void vectorArithmetic() {
    IntVec a = words(-9, 10, 6), b = new IntVec(List.of(2, 5, -3));
    assertEquals(words(-7, 15, 3), a.add(b));
    assertEquals(a.add(b), IntVec.plus(a, b));
    assertEquals(words(-11, 5, 9), a.sub(b));
    assertEquals(a.sub(b), IntVec.minus(a, b));
    assertEquals(words(-4, 2, -2), IntVec.devide(a, b));
    assertThrows(ArithmeticException.class, () -> IntVec.devide(a, words(2, 0, 1)));
    assertEquals(words(-18, 50, -18), IntVec.multEl(a, b));
    assertEquals(words(-4, 5, 3), a.mult(0.5));
    assertEquals(1, IntVec.getNumberAbove(a.get(), 6));
    assertThrows(RuntimeException.class, () -> a.add(new IntVec(2)));
    assertEquals(words(-9, 10, 6), a);
    var unit = words(-1, 0, 0);
    unit.norm2One();
    assertEquals(words(-1, 0, 0), unit);
    var r = new IntVec(5);
    r.setRNDvalue(2, 0);
    r.setRNDvalue(0);
    assertTrue(r.allFieldsEquals(2));
    assertEquals(7, IntVec.getRND(7).length);
  }

  @Test
  void hashControl() {
    int[] data = {1, 2, 3};
    IntVec a = new IntVec(data);
    data[0] = 10;
    assertEquals(1, a.get(0));
    assertSame(a.get(), a.toArray());
    int h = a.hashCode();
    assertEquals(h, new IntVec(a).hashCode());
    assertEquals(IntVec.calculateHashCode(a), IntVec.calculateHashCode(new IntVec(a)));
    a.get()[0] = 8;
    a.calculateHashCode();
    assertEquals(words(8, 2, 3).hashCode(), a.hashCode());
    a.set(6);
    assertTrue(a.allFieldsEquals(6));
    a.set(words(9, 8, 7));
    a.set(1, 5);
    assertEquals(words(9, 5, 7).hashCode(), a.hashCode());
    a.resize(3);
    assertArrayEquals(new int[] {9, 5, 7}, a.get());
    a.resize(4);
    assertArrayEquals(new int[] {9, 5, 7, 0}, a.get());
    a.reduce(List.of(2, 0, 0));
    assertArrayEquals(new int[] {7, 9, 9}, a.get());
  }

  @Test
  void hashAfterMutation() throws Exception {
    for (int op = 0; op < 3; op++) {
      IntVec a = op == 0 ? words(1) : words(1, 4);
      int before = a.hashCode();
      if (op == 0) a.copy(words(4));
      else if (op == 1) a.reduce(List.of(1));
      else a.resize(1);
      int expected = op == 2 ? 1 : 4;
      assertEquals(words(expected), a);
      assertNotEquals(before, expected);
      assertEquals(PIN ? before : expected, a.hashCode());
      assertEquals(PIN ? 2 : 1, new HashSet<>(List.of(a, words(expected))).size());
      a.calculateHashCode();
      assertEquals(expected, a.hashCode());
    }
  }

  @Test
  void orderingControl() {
    IntVec a = words(1, -2), b = words(1, -1);
    assertTrue(a.compareTo(b) < 0);
    assertTrue(b.compareTo(a) > 0);
    assertFalse(a.equal(b));
    assertEquals(0, a.compareTo(new IntVec(a)));
    assertTrue(a.equal(new IntVec(a)));
    assertNotEquals(a, words(1));
  }

  @Test
  void prefixOrder() {
    for (IntVec a : List.of(words(), words(1))) {
      IntVec b = words(1, 2);
      assertEquals(PIN ? 0 : -1, Integer.signum(a.compareTo(b)));
      if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> b.compareTo(a));
      else {
        assertTrue(b.compareTo(a) > 0);
        assertEquals(2, new TreeSet<>(List.of(a, b)).size());
      }
    }
  }

  @Test
  void equalsOther() {
    var x = words(1);
    if (PIN) {
      assertThrows(NullPointerException.class, () -> x.equals(null));
      assertThrows(ClassCastException.class, () -> x.equals(1));
    } else {
      assertFalse(x.equals(null));
      assertFalse(x.equals(1));
    }
  }

  @Test
  void denseControl() throws Exception {
    int a = 0x81234567, b = 0x80001010;
    IntVec source = words(a, b);
    String dense = binary(a) + binary(b);
    assertEquals(dense, source.toStringBinaryDense());
    assertEquals(source, IntVec.readBitStringDense(dense));
    assertEquals(binary(a), IntVec.toStringBinary(a, false));
    assertEquals(String.join(" ", binary(a).split("")), IntVec.toStringBinary(a));
    assertEquals(String.join(" ", dense.split("")), source.toStringBinary());
    assertEquals("81234567 80001010", source.toStringHex());
    assertThrows(RuntimeException.class, () -> IntVec.readBitStringDense("1"));
    assertThrows(RuntimeException.class, () -> IntVec.readBitStringDense("0".repeat(31) + "2"));
    File file = dir.resolve("bits").toFile();
    var values = List.of(source, words(), words(0));
    IntVec.writeBitStringDense(file, values);
    assertEquals(dense + "\n\n" + "0".repeat(32), Files.readString(file.toPath()));
    assertEquals(values, IntVec.readBitStringDense(file));
  }

  @Test
  void lastEmpty() throws Exception {
    File file = dir.resolve("empty").toFile();
    for (List<IntVec> values :
        List.of(List.<IntVec>of(), List.of(words()), List.of(words(1), words(), words()))) {
      IntVec.writeBitStringDense(file, values);
      var restored = IntVec.readBitStringDense(file);
      assertEquals(
          PIN && !values.isEmpty() ? values.subList(0, values.size() - 1) : values, restored);
    }
  }

  private static IntVec roundTrip(IntVec v) throws IOException {
    return IntVec.read(new ByteArrayInputStream(v.write2String().getBytes(StandardCharsets.UTF_8)));
  }

  @Test
  void textControl() throws Exception {
    Locale old = Locale.getDefault(Locale.Category.FORMAT);
    try {
      Locale.setDefault(Locale.Category.FORMAT, Locale.US);
      IntVec x = new IntVec();
      x.read(" '5'  -2.9 3.7");
      assertEquals(words(5, -2, 3), x);
      assertEquals("5 -2 3", x.toString());
      assertEquals("005 -002 003 ", x.toString(2));
      Path file = Files.writeString(dir.resolve("rows"), "5 -2 3\n7 8\n");
      assertArrayEquals(new IntVec[] {x, words(7, 8)}, IntVec.read(file.toFile()));
      for (var v : List.of(words(), x, words(Integer.MIN_VALUE, Integer.MAX_VALUE))) {
        IntVec copy = roundTrip(v);
        assertEquals(v, copy);
        assertEquals(v.hashCode(), copy.hashCode());
      }
    } finally {
      Locale.setDefault(Locale.Category.FORMAT, old);
    }
  }

  @Test
  void localizedWire() throws Exception {
    Locale old = Locale.getDefault(Locale.Category.FORMAT);
    try {
      Locale.setDefault(Locale.Category.FORMAT, Locale.forLanguageTag("ar-EG-u-nu-arab"));
      var v = words(127, -9);
      assertTrue(v.toString().contains("\u0661"));
      if (PIN) assertThrows(NumberFormatException.class, () -> roundTrip(v));
      else {
        assertTrue(v.write2String().endsWith(" 127 -9"));
        assertEquals(v, roundTrip(v));
      }
    } finally {
      Locale.setDefault(Locale.Category.FORMAT, old);
    }
  }

  @Test
  void equalSequences() {
    int[] alphabet = {0, -1, Integer.MIN_VALUE, Integer.MAX_VALUE};
    var all = new ArrayList<IntVec>();
    // Each ordinal is a distinct word sequence, including leading zeroes.
    for (int length = 0; length <= 3; length++)
      for (int ordinal = 0; ordinal < (1 << (2 * length)); ordinal++) {
        int[] sequence = new int[length];
        for (int i = 0; i < length; i++) sequence[i] = alphabet[(ordinal >>> (2*i)) & 3];
        all.add(words(sequence));
      }
    for (int i = 0; i < all.size(); i++) {
      var copy = new IntVec(all.get(i));
      assertNotSame(all.get(i), copy);
      for (int j = 0; j < all.size(); j++) {
        assertEquals(i == j, copy.equals(all.get(j)));
        assertEquals(i == j, all.get(j).equals(copy));
      }
    }
  }
}
