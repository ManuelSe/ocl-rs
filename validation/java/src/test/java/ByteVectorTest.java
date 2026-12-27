import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.util.datamodel.ByteVec;
import java.io.*;
import java.nio.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.parallel.ResourceLock;
import org.junit.jupiter.api.parallel.Resources;

class ByteVectorTest {
  private static final boolean PIN = true;
  @TempDir Path dir;

  private static ByteVec vector(int... values) {
    byte[] data = new byte[values.length];
    for (int i = 0; i < values.length; i++) data[i] = (byte) values[i];
    return new ByteVec(data);
  }

  private static int population(int value) {
    int sum = 0;
    while (value > 0) {
      sum += value % 2;
      value /= 2;
    }
    return sum;
  }

  @Test
  void bitControl() {
    ByteVec a = vector(0, 3), b = vector(0, 5);
    assertEquals(2, a.getBitsSet());
    assertEquals(1d / 3, ByteVec.getTanimotoDistBitWise(a, b));
    assertEquals(0, ByteVec.getTanimotoDistBitWise(vector(1), vector(2)));
    assertEquals(0, ByteVec.getTanimotoDistBitWise(vector(), vector()));
    assertEquals(0, ByteVec.getTanimotoDistBitWise(vector(0), vector(0)));
  }

  @Test
  void signedBits() {
    ByteVec[] values = new ByteVec[256];
    for (int i = 0; i < 256; i++) {
      values[i] = vector(i);
      assertEquals(population(i) + (PIN && i >= 128 ? 24 : 0), values[i].getBitsSet());
    }
    for (int i = 0; i < 256; i++)
      for (int j = 0; j < 256; j++) {
        int both = population(i & j), either = population(i | j);
        if (PIN && i >= 128 && j >= 128) both += 24;
        if (PIN && (i >= 128 || j >= 128)) either += 24;
        assertEquals(
            either == 0 ? 0 : (double) both / either,
            ByteVec.getTanimotoDistBitWise(values[i], values[j]));
      }
    assertEquals(
        PIN ? 25d / 26 : 0.5, ByteVec.getTanimotoDistBitWise(vector(128, 0), vector(128, 1)));
  }

  @Test
  void displayControl() {
    ByteVec v = vector(0, 5);
    assertEquals("0000000000000101", v.toBinaryStringDense());
    assertEquals("0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 1 ", v.toBinaryString());
    assertEquals("", vector().toBinaryStringDense());
    assertEquals("", vector().toBinaryString());
  }

  @Test
  void signedDisplay() {
    for (int i = 0; i < 256; i++) {
      String expected = Integer.toBinaryString(256 + i).substring(1);
      if (PIN && i >= 128) expected = "1".repeat(24) + expected;
      ByteVec v = vector(i);
      assertEquals(expected, v.toBinaryStringDense());
      assertEquals(String.join(" ", expected.split("")) + " ", v.toBinaryString());
    }
    assertEquals(PIN ? 72 : 24, vector(255, 0, 128).toBinaryStringDense().length());
  }

  @Test
  void byteOrders() {
    int[] input = {0x80017fff, 0x01020304, -1};
    ByteBuffer big = ByteBuffer.allocate(12).order(ByteOrder.BIG_ENDIAN);
    ByteBuffer little = ByteBuffer.allocate(12).order(ByteOrder.LITTLE_ENDIAN);
    for (int n : input) {
      big.putInt(n);
      little.putInt(n);
      assertArrayEquals(ByteBuffer.allocate(4).putInt(n).array(), ByteVec.toByteArray(n));
    }
    assertArrayEquals(big.array(), ByteVec.toByteArray(input));
    assertArrayEquals(little.array(), new ByteVec(input).get());
    assertNull(ByteVec.toByteArray((int[]) null));
    assertNull(ByteVec.toByteArray((double[]) null));
    long[] patterns = {
      0, Long.MIN_VALUE, 0x7ff8000000001234L, 0xfff0000000000000L, 0x3ff0000000000000L
    };
    ByteBuffer expected = ByteBuffer.allocate(patterns.length * 8);
    double[] numbers = new double[patterns.length];
    for (int i = 0; i < patterns.length; i++) {
      long value = patterns[i];
      expected.putLong(value);
      numbers[i] = Double.longBitsToDouble(value);
      assertArrayEquals(ByteBuffer.allocate(8).putLong(value).array(), ByteVec.toByteArray(value));
    }
    assertArrayEquals(expected.array(), ByteVec.toByteArray(numbers));
    byte[] data = {1, 2, -3};
    byte[] rev = ByteVec.reverse(data);
    assertArrayEquals(new byte[] {-3, 2, 1}, rev);
    assertArrayEquals(data, ByteVec.reverse(rev));
    assertNotSame(data, rev);
  }

  private static ByteVec roundTrip(ByteVec x) throws Exception {
    var stream = new ByteArrayOutputStream();
    try (var out = new ObjectOutputStream(stream)) {
      out.writeObject(x);
    }
    try (var in = new ObjectInputStream(new ByteArrayInputStream(stream.toByteArray()))) {
      return (ByteVec) in.readObject();
    }
  }

  @Test
  void valueControl() throws Exception {
    byte[] raw = {1, 2, -3};
    var a = new ByteVec(raw);
    raw[0] = 9;
    assertEquals(1, a.get(0));
    var copy = new ByteVec(a);
    assertNotSame(a.get(), copy.get());
    assertSame(a.get(), a.toArray());
    assertTrue(a.equal(copy));
    assertEquals(a, copy);
    assertEquals(ByteVec.getHashCode(new byte[] {1, 2, -3}), a.hashCode());
    assertEquals(copy, roundTrip(a));
    assertEquals(copy.hashCode(), roundTrip(a).hashCode());
    assertTrue(vector(90).compareTo(vector(0, 0)) < 0);
    assertTrue(vector(-128, 0).compareTo(vector(90)) > 0);
    assertTrue(vector(1, -1).compareTo(vector(1, 2)) < 0);
    assertTrue(vector(1, 2).compareTo(vector(1, -1)) > 0);
    assertEquals(0, copy.compareTo(a));
    assertNotEquals(vector(1), vector(1, 2));
    assertNotEquals(vector(1, 2), vector(1, -1));
    a.reduce(new Vector<>(List.of(2, 0, 2)));
    assertArrayEquals(new byte[] {-3, 1, -3}, a.get());
    assertEquals(3, copy.size());
    assertEquals(2, copy.get(1));
  }

  @Test
  void equalKeys() throws Exception {
    var zeros = new ByteVec(3);
    var words = new ByteVec(new int[] {0x01020304});
    var changed = vector(1, 2);
    changed.set(1, (byte) 3);
    var joined = new ByteVec("A");
    joined.append("B");
    var exposed = vector(6, 7);
    byte[] storage = exposed.get();
    storage[0] = 8;
    var retained = vector(7, 8);
    byte[] alias = retained.toArray();
    retained.set((byte) 9);
    alias[1] = 10;
    for (ByteVec key : List.of(zeros, words, changed, joined, exposed, retained)) {
      var fresh = new ByteVec(key);
      assertEquals(0, key.compareTo(fresh));
      assertEquals(!PIN, key.equals(fresh));
      assertEquals(!PIN, fresh.equal(key));
      assertEquals(!PIN, key.hashCode() == fresh.hashCode());
      assertEquals(PIN ? 2 : 1, new HashSet<>(List.of(key, fresh)).size());
      assertEquals(!PIN, fresh.equals(roundTrip(key)));
    }
    if (!PIN) {
      assertEquals(exposed.hashCode(), ByteVec.getHashCode(storage));
      storage[1] = 42;
      assertEquals(vector(8, 42), exposed);
      assertEquals(vector(8, 42).hashCode(), exposed.hashCode());
    }
  }

  @Test
  void equalityControl() {
    assertTrue(vector(2, 3).equals(vector(2, 3)));
    assertFalse(vector(2, 3).equals(vector(3, 2)));
    var first = new ByteVec(1);
    var second = new ByteVec(1);
    first.set(0, (byte) 1);
    second.set(0, (byte) 2);
    assertFalse(first.equals(second));
  }

  @Test
  void foreignEquality() {
    var x = vector(1);
    if (PIN) {
      assertThrows(NullPointerException.class, () -> x.equals(null));
      assertThrows(ClassCastException.class, () -> x.equals("1"));
    } else {
      assertFalse(x.equals(null));
      assertFalse(x.equals("1"));
      assertFalse(x.equal(null));
    }
  }

  @Test
  void arithmetic() {
    var a = vector(127, -128, 6);
    var b = vector(1, -1, -3);
    assertArrayEquals(new byte[] {-128, 127, 3}, a.add(b).get());
    assertArrayEquals(a.add(b).get(), ByteVec.plus(a, b).get());
    assertArrayEquals(new byte[] {126, -127, 9}, a.sub(b).get());
    assertArrayEquals(a.sub(b).get(), ByteVec.minus(a, b).get());
    assertArrayEquals(new byte[] {127, -128, -2}, ByteVec.devide(a, b).get());
    assertArrayEquals(new byte[] {127, -128, -18}, ByteVec.multEl(a, b).get());
    assertArrayEquals(new byte[] {63, -64, 3}, a.mult(0.5).get());
    assertThrows(RuntimeException.class, () -> a.add(vector(1)));
    assertThrows(ArithmeticException.class, () -> ByteVec.devide(a, vector(1, 0, 3)));
    assertArrayEquals(new byte[] {127, -128, 6}, a.get());
  }

  @Test
  void distances() throws Exception {
    ByteVec a = vector(3, 4), b = vector(0, 0);
    assertEquals(5, a.getNorm());
    assertEquals(5, ByteVec.euclideanDistance(a, b));
    assertEquals(25, ByteVec.EuclideanDistanceFast(a, b));
    assertEquals(Math.sqrt(7), ByteVec.manhattanBlockDistance(a, b));
    assertEquals(91, ByteVec.cubicDistance(a, b));
    assertEquals(5, ByteVec.distance(b, a, ByteVec.EUCLIDEAN));
    assertEquals(25, ByteVec.distance(b, a, ByteVec.EUCLIDEAN_FAST));
    assertEquals(255, ByteVec.euclideanDistance(vector(-128), vector(127)));
    assertThrows(
        ArrayIndexOutOfBoundsException.class, () -> ByteVec.EuclideanDistanceFast(a, vector(1)));
    assertThrows(Exception.class, () -> ByteVec.distance(a, b, -1));
    // ByteVec.Cosine explicitly requires normalized operands.
    var pos = vector(5, 0);
    pos.norm2One();
    var neg = vector(-1, 0);
    assertEquals(-1, ByteVec.Cosine(pos, neg));
    assertEquals(-1, ByteVec.distance(neg, pos, ByteVec.COSINE));
    assertEquals(0, ByteVec.Cosine(pos, vector(0, 1)));
  }

  @Test
  void signedNumericScores() throws Exception {
    ByteVec a = vector(1, 2), b = vector(3, 4);
    assertEquals(11, ByteVec.mult(a, b));
    assertEquals(11, ByteVec.mult(a.get(), b.get()));
    assertEquals(11d / 19, ByteVec.getTanimotoDist(a, b));
    assertEquals(11d / 19, ByteVec.getTanimotoDist(b.get(), a.get()));
    assertEquals(1 - 11d / 19, ByteVec.getTanimotoDistInv(a, b));
    assertEquals(11d / 19, ByteVec.distance(a, b, ByteVec.TANIMOTO));
    assertEquals(1 - 11d / 19, ByteVec.distance(a, b, ByteVec.TANIMOTO_INV));
    assertEquals(-128, ByteVec.mult(vector(-128), vector(1)));
    assertTrue(Double.isNaN(ByteVec.getTanimotoDist(vector(0), vector(0))));
  }

  @Test
  void fixtures() {
    for (ByteVec sample :
        List.of(ByteVec.testS1(), ByteVec.testTakeda1(), ByteVec.test01(), ByteVec.meanClust())) {
      assertTrue(sample.size() > 0);
      assertEquals(1, ByteVec.getTanimotoDist(sample, sample));
      assertEquals(0, ByteVec.euclideanDistance(sample, new ByteVec(sample)));
    }
  }

  @Test
  @ResourceLock(Resources.LOCALE)
  void formattedNumbers() {
    var saved = Locale.getDefault(Locale.Category.FORMAT);
    try {
      Locale.setDefault(Locale.Category.FORMAT, Locale.US);
      var a = vector(-128, 3);
      assertEquals("-128 3 ", a.toString());
      assertEquals("-128.00 3.00 ", a.toString(2));
      assertEquals("-128 3", ByteVec.toString(a.get()));
      assertEquals("-128,3", ByteVec.toString(a.get(), ","));
    } finally {
      Locale.setDefault(Locale.Category.FORMAT, saved);
    }
  }

  @Test
  void asciiControl() throws Exception {
    var v = new ByteVec("ab");
    v.append("cd");
    assertEquals("abcd", v.toStringString());
    String id = new SmilesParser().parseMolecule("F[C@](Cl)(Br)I").getIDCode();
    ByteVec key = new ByteVec(id);
    assertEquals(id, key.toStringString());
    StereoMolecule back = new IDCodeParser().getCompactMolecule(key.toStringString());
    assertEquals(5, back.getAllAtoms());
    assertEquals(id, back.getIDCode());
  }

  // A separate VM keeps default charset selection and static RNG state out of other tests.
  public static class Text {
    public static void main(String[] args) {
      String first = "caf\u00e9", second = "\u03b1\ud83c\udf0a";
      ByteVec v = new ByteVec(first);
      v.append(second);
      String all = first + second;
      System.out.print(Arrays.equals(all.getBytes(StandardCharsets.UTF_8), v.get()));
      System.out.print("/" + all.equals(v.toStringString()));
    }
  }

  @Test
  void textRoundTrip() throws Exception {
    assertEquals(0, new ByteVec("").size());
    assertEquals(PIN ? "true/false" : "true/true", process(Text.class, "UTF-8"));
    assertEquals(PIN ? "false/false" : "true/true", process(Text.class, "US-ASCII"));
  }

  @Test
  void randomControl() {
    var v = vector(1, 2, 3);
    v.setRNDvalue(5, 0);
    v.setRNDvalue(0);
    assertEquals(vector(5, 5, 5), v);
    assertEquals(0, ByteVec.initRND((byte) 0, (byte) 1, 4, 0).size());
    var empty = ByteVec.initRND((byte) 0, (byte) 1, 0, 2);
    assertEquals(2, empty.size());
    assertEquals(0, empty.get(0).size());
    assertNotSame(empty.get(0), empty.get(1));
    assertThrows(IllegalArgumentException.class, () -> new ByteVec(1).initRND((byte) 2, (byte) 2));
  }

  public static class Samples {
    public static void main(String[] args) {
      ByteVec.RANDOM.setSeed(0);
      var v = new ByteVec(1);
      v.initRND((byte) 2, (byte) 6);
      System.out.print(v.get(0) + "/");
      ByteVec.RANDOM.setSeed(131);
      Random check = new Random(131);
      try {
        for (int[] range : new int[][] {{-128, 127}, {-128, 0}, {2, 6}, {-9, -8}}) {
          int min = range[0], max = range[1];
          var vectors = ByteVec.initRND((byte) min, (byte) max, 17, 8);
          if (vectors.size() != 8) throw new AssertionError();
          for (ByteVec item : vectors) {
            if (item.size() != 17) throw new AssertionError();
            for (int i = 0; i < 17; i++)
              if (item.get(i) != min + check.nextInt(max - min)) throw new AssertionError();
          }
        }
        System.out.print("ok");
      } catch (IllegalArgumentException bad) {
        System.out.print("invalid");
      }
    }
  }

  @Test
  void seededRange() throws Exception {
    var empty = new ByteVec(0);
    empty.initRND((byte) 2, (byte) 6);
    assertEquals(0, empty.size());
    assertEquals(PIN ? "10/invalid" : "4/ok", process(Samples.class, "UTF-8"));
  }

  private String process(Class<?> check, String encoding) throws Exception {
    Set<String> paths = new LinkedHashSet<>();
    for (Class<?> t : List.of(ByteVectorTest.class, ByteVec.class, StereoMolecule.class))
      paths.add(Path.of(t.getProtectionDomain().getCodeSource().getLocation().toURI()).toString());
    Process p =
        new ProcessBuilder(
                Path.of(System.getProperty("java.home"), "bin", "java").toString(),
                "-Duser.home=" + dir,
                "-Dfile.encoding=" + encoding,
                "-cp",
                String.join(File.pathSeparator, paths),
                check.getName())
            .directory(dir.toFile())
            .start();
    try {
      assertTrue(p.waitFor(20, TimeUnit.SECONDS));
      assertEquals(0, p.exitValue());
      return new String(p.getInputStream().readAllBytes(), StandardCharsets.US_ASCII);
    } finally {
      p.destroyForcibly();
    }
  }
}
