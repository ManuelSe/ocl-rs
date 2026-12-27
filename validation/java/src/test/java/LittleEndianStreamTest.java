import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.LittleEndianDataInputStream;
import com.actelion.research.util.LittleEndianDataOutputStream;
import java.io.*;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.util.Arrays;
import java.util.HexFormat;
import java.util.SplittableRandom;
import org.junit.jupiter.api.Test;

@SuppressWarnings("deprecation")
class LittleEndianStreamTest {
  private static final boolean PIN = true;

  private static byte[] hex(String bytes) {
    return HexFormat.of().parseHex(bytes.replace(" ", ""));
  }

  private static LittleEndianDataInputStream input(byte[] bytes) {
    return new LittleEndianDataInputStream(new ByteArrayInputStream(bytes));
  }

  @Test
  void mixedRecord() throws IOException {
    byte[] wire =
        hex("00 01 80 ff 3412 feff 00d8 efcdab89 1032547698badcfe 000080bf 0000000000000440");
    var sink = new ByteArrayOutputStream();
    var out = new LittleEndianDataOutputStream(sink);
    out.writeBoolean(false);
    out.writeBoolean(true);
    out.writeByte(0x180);
    out.write(-1);
    out.writeShort(0x11234);
    out.writeShort(-2);
    out.writeChar(0x1d800);
    out.writeInt(0x89abcdef);
    out.writeLong(0xfedcba9876543210L);
    out.writeFloat(-1);
    out.writeDouble(2.5);
    assertEquals(wire.length, out.size());
    assertArrayEquals(wire, sink.toByteArray());
    assertFalse(Arrays.equals(hex("89abcdef"), Arrays.copyOfRange(wire, 10, 14)));

    var in = input(wire);
    assertFalse(in.readBoolean());
    assertTrue(in.readBoolean());
    assertEquals(-128, in.readByte());
    assertEquals(255, in.readUnsignedByte());
    assertEquals(0x1234, in.readUnsignedShort());
    assertEquals(-2, in.readShort());
    assertEquals(0xd800, in.readChar());
    assertEquals(0x89abcdef, in.readInt());
    assertEquals(0xfedcba9876543210L, in.readLong());
    assertEquals(-1f, in.readFloat());
    assertEquals(2.5, in.readDouble());
    assertThrows(EOFException.class, in::readByte);
  }

  @Test
  void everyOctetAndWord() throws IOException {
    var wire = ByteBuffer.allocate(256 + 2 * 65536).order(ByteOrder.LITTLE_ENDIAN);
    var sink = new ByteArrayOutputStream();
    var out = new LittleEndianDataOutputStream(sink);
    for (int i = 0; i < 256; i++) {
      wire.put((byte) i);
      out.writeByte(i);
    }
    for (int i = 0; i < 65536; i++) {
      wire.putShort((short) i);
      out.writeShort(i);
    }
    assertArrayEquals(wire.array(), sink.toByteArray());
    var signed = input(wire.array());
    var unsigned = input(wire.array());
    var other = input(wire.array());
    for (int i = 0; i < 256; i++) {
      assertEquals((byte) i, signed.readByte());
      assertEquals(i, unsigned.readUnsignedByte());
      assertEquals(i != 0, other.readBoolean());
    }
    sink.reset();
    for (int i = 0; i < 65536; i++) {
      assertEquals((short) i, signed.readShort());
      assertEquals(i, unsigned.readUnsignedShort());
      assertEquals((char) i, other.readChar());
      out.writeChar(i);
    }
    assertArrayEquals(Arrays.copyOfRange(wire.array(), 256, wire.capacity()), sink.toByteArray());
  }

  @Test
  void wideIntegers() throws IOException {
    var random = new SplittableRandom(0x1eaf);
    var wire = ByteBuffer.allocate(12 * 4096).order(ByteOrder.LITTLE_ENDIAN);
    var sink = new ByteArrayOutputStream();
    var out = new LittleEndianDataOutputStream(sink);
    for (int i = 0; i < 4096; i++) {
      int x = i < 32 ? 1 << i : i < 64 ? ~(1 << (i - 32)) : random.nextInt();
      long y = i < 64 ? 1L << i : i < 128 ? ~(1L << (i - 64)) : random.nextLong();
      wire.putInt(x).putLong(y);
      out.writeInt(x);
      out.writeLong(y);
    }
    assertArrayEquals(wire.array(), sink.toByteArray());
    wire.flip();
    var in = input(wire.array());
    while (wire.hasRemaining()) {
      assertEquals(wire.getInt(), in.readInt());
      assertEquals(wire.getLong(), in.readLong());
    }
  }

  @Test
  void floatingBits() throws IOException {
    // Quiet NaNs retain their payload when read. DataOutput writes one canonical NaN per width.
    int[] single = {
      0,
      0x80000000,
      1,
      0x007fffff,
      0x00800000,
      0x7f7fffff,
      0x7f800000,
      0xff800000,
      0x7fc00001,
      0xffcabcde
    };
    long[] wide = {
      0,
      Long.MIN_VALUE,
      1,
      0xfffffffffffffL,
      0x10000000000000L,
      0x7fefffffffffffffL,
      0x7ff0000000000000L,
      0xfff0000000000000L,
      0x7ff8000000000001L,
      0xfffabcdef0000000L
    };
    var sink = new ByteArrayOutputStream();
    var out = new LittleEndianDataOutputStream(sink);
    var expected =
        ByteBuffer.allocate(4 * single.length + 8 * wide.length).order(ByteOrder.LITTLE_ENDIAN);
    for (int bits : single) {
      byte[] wire = ByteBuffer.allocate(4).order(ByteOrder.LITTLE_ENDIAN).putInt(bits).array();
      assertEquals(bits, Float.floatToRawIntBits(input(wire).readFloat()));
      out.writeFloat(Float.intBitsToFloat(bits));
      expected.putInt((bits & 0x7fffffff) > 0x7f800000 ? 0x7fc00000 : bits);
    }
    for (long bits : wide) {
      byte[] wire = ByteBuffer.allocate(8).order(ByteOrder.LITTLE_ENDIAN).putLong(bits).array();
      assertEquals(bits, Double.doubleToRawLongBits(input(wire).readDouble()));
      out.writeDouble(Double.longBitsToDouble(bits));
      expected.putLong((bits & Long.MAX_VALUE) > 0x7ff0000000000000L ? 0x7ff8000000000000L : bits);
    }
    assertArrayEquals(expected.array(), sink.toByteArray());
  }

  @Test
  void textFormats() throws IOException {
    var sink = new ByteArrayOutputStream();
    var out = new LittleEndianDataOutputStream(sink);
    String s = "A\0\u00e9\u20ac\ud83d\ude00";
    out.writeBytes(s);
    out.writeChars(s);
    out.writeUTF(s);
    out.writeUTF("");
    byte[] wire =
        hex("4100e9ac3d00 41000000e900ac203dd800de 000e 41c080c3a9e282aceda0bdedb880 0000");
    assertArrayEquals(wire, sink.toByteArray());
    assertEquals(wire.length, out.size());
    var in = input(wire);
    assertEquals(s.length(), in.skipBytes(s.length()));
    for (char c : s.toCharArray()) assertEquals(c, in.readChar());
    assertEquals(s, in.readUTF());
    assertEquals("", in.readUTF());
    // The static helper reads the prefix through its caller's DataInput.
    assertEquals("A", LittleEndianDataInputStream.readUTF(input(hex("010041"))));
    assertEquals(
        "A",
        LittleEndianDataInputStream.readUTF(
            new DataInputStream(new ByteArrayInputStream(hex("000141")))));
    assertThrows(EOFException.class, () -> input(hex("010041")).readUTF());
    assertThrows(UTFDataFormatException.class, () -> input(hex("0001c0")).readUTF());
  }

  @Test
  void utfLengthBoundary() throws IOException {
    var sink = new ByteArrayOutputStream();
    var out = new LittleEndianDataOutputStream(sink);
    String max = "\u20ac".repeat(21845);
    out.writeUTF(max);
    assertEquals(65537, out.size());
    assertEquals(max, new DataInputStream(new ByteArrayInputStream(sink.toByteArray())).readUTF());
    assertThrows(UTFDataFormatException.class, () -> out.writeUTF(max + "x"));
    assertEquals(65537, out.size());
    assertEquals(65537, sink.size());
  }

  @FunctionalInterface
  interface Read {
    void apply(LittleEndianDataInputStream in) throws IOException;
  }

  private static void truncated(int width, Read... operations) {
    for (Read op : operations) {
      for (int n = 0; n < width; n++) {
        var source = new ByteArrayInputStream(new byte[n]);
        var in = new LittleEndianDataInputStream(source);
        assertThrows(EOFException.class, () -> op.apply(in));
        assertEquals(0, source.available());
      }
    }
  }

  @Test
  void truncatedFields() {
    truncated(1, in -> in.readByte(), in -> in.readUnsignedByte(), in -> in.readBoolean());
    truncated(2, in -> in.readShort(), in -> in.readUnsignedShort(), in -> in.readChar());
    truncated(4, in -> in.readInt(), in -> in.readFloat());
    truncated(8, in -> in.readLong(), in -> in.readDouble());
    byte[] target = hex("ffffffff");
    assertThrows(EOFException.class, () -> input(hex("0102")).readFully(target, 1, 3));
    assertArrayEquals(hex("ff0102ff"), target);
  }

  @Test
  void fragmentedReads() throws IOException {
    var source =
        new ByteArrayInputStream(hex("0102030405060708090a0b0c0d0e0f")) {
          @Override
          public int read(byte[] b, int off, int len) {
            return super.read(b, off, Math.min(1, len));
          }
        };
    var in = new LittleEndianDataInputStream(source);
    byte[] b = new byte[3];
    assertEquals(1, in.read(b, 1, 2));
    assertArrayEquals(hex("000100"), b);
    in.readFully(b);
    assertArrayEquals(hex("020304"), b);
    assertEquals(0x0c0b0a0908070605L, in.readLong());
    assertEquals(0, in.skipBytes(-1));
    assertEquals(3, in.skipBytes(100));
    assertEquals(0, in.skipBytes(1));
    assertEquals(-1, in.read(b, 0, 3));
  }

  @Test
  void sliceBoundaries() throws IOException {
    var in = input(hex("010203"));
    byte[] b = hex("ffffffff");
    in.readFully(b, 4, 0);
    assertThrows(NullPointerException.class, () -> in.readFully(null));
    assertThrows(IndexOutOfBoundsException.class, () -> in.readFully(b, -1, 1));
    assertThrows(IndexOutOfBoundsException.class, () -> in.readFully(b, 2, 3));
    assertThrows(IndexOutOfBoundsException.class, () -> in.readFully(b, 2, Integer.MAX_VALUE));
    assertThrows(IndexOutOfBoundsException.class, () -> in.read(b, 0, -1));
    in.readFully(b, 1, 2);
    assertArrayEquals(hex("ff0102ff"), b);
    assertEquals(3, in.readUnsignedByte());
    var sink = new ByteArrayOutputStream();
    var out = new LittleEndianDataOutputStream(sink);
    assertThrows(IndexOutOfBoundsException.class, () -> out.write(b, 0, -1));
    assertEquals(0, out.size());
    out.write(b, 1, 2);
    out.write(b);
    assertEquals(6, out.size());
    assertArrayEquals(hex("0102ff0102ff"), sink.toByteArray());
  }

  @Test
  @org.junit.jupiter.api.parallel.ResourceLock(org.junit.jupiter.api.parallel.Resources.SYSTEM_ERR)
  void negativeLength() throws IOException {
    // endian-001. The pin prints a diagnostic and returns normally.
    var in = input(hex("a5"));
    byte[] b = hex("11");
    var original = System.err;
    var diagnostics = new ByteArrayOutputStream();
    try (var capture = new PrintStream(diagnostics)) {
      System.setErr(capture);
      for (int len : new int[] {-1, Integer.MIN_VALUE}) {
        if (PIN) in.readFully(b, 0, len);
        else assertThrows(IndexOutOfBoundsException.class, () -> in.readFully(b, 0, len));
      }
    } finally {
      System.setErr(original);
    }
    assertEquals(PIN, diagnostics.size() > 0);
    assertArrayEquals(hex("11"), b);
    assertEquals(0xa5, in.readUnsignedByte());
  }

  @Test
  void lineTerminators() throws IOException {
    var in = input(hex("410d0a420a430d440d"));
    for (String line : new String[] {"A", "B", "C", "D"}) assertEquals(line, in.readLine());
    assertNull(in.readLine());
    for (String end : new String[] {"0d0a", "0a"}) {
      var raw = input(hex("41" + end + "ff"));
      assertEquals("A", raw.readLine());
      byte[] b = new byte[1];
      assertEquals(1, raw.read(b, 0, 1));
      assertEquals(-1, b[0]);
    }
    var typed = input(hex("410dff42"));
    assertEquals("A", typed.readLine());
    assertEquals(0x42ff, typed.readUnsignedShort());
  }

  @Test
  void afterCarriageReturn() throws IOException {
    // endian-002. readLine may have saved a non-LF byte in a pushback stream.
    var in = input(hex("410d4243"));
    assertEquals("A", in.readLine());
    byte[] b = hex("ffffff");
    assertEquals(1, in.read(b, 1, 1));
    assertArrayEquals(hex(PIN ? "ff43ff" : "ff42ff"), b);
    assertEquals(PIN ? 'B' : 'C', in.readUnsignedByte());
    assertEquals(-1, in.read(b, 0, 1));
    var last = input(hex("0d80"));
    assertEquals("", last.readLine());
    assertEquals(PIN ? -1 : 1, last.read(b, 0, 1));
    if (PIN) assertEquals(128, last.readUnsignedByte());
    else assertEquals((byte) 0x80, b[0]);
    assertThrows(EOFException.class, last::readByte);
  }

  @Test
  void streamFailures() throws IOException {
    IOException failure = new IOException("synthetic I/O error");
    var source =
        new InputStream() {
          @Override
          public int read() throws IOException {
            throw failure;
          }

          @Override
          public void close() throws IOException {
            throw failure;
          }
        };
    var in = new LittleEndianDataInputStream(source);
    assertSame(failure, assertThrows(IOException.class, in::readLong));
    assertSame(failure, assertThrows(IOException.class, in::close));
    var out =
        new LittleEndianDataOutputStream(
            new OutputStream() {
              @Override
              public void write(int b) throws IOException {
                throw failure;
              }

              @Override
              public void flush() throws IOException {
                throw failure;
              }
            });
    assertSame(failure, assertThrows(IOException.class, () -> out.writeLong(1)));
    assertSame(failure, assertThrows(IOException.class, out::flush));
    assertEquals(0, out.size());
  }

  @Test
  void lifecycle() throws IOException {
    var sink =
        new ByteArrayOutputStream() {
          int flushes;
          boolean closed;

          @Override
          public void flush() {
            flushes++;
          }

          @Override
          public void close() {
            closed = true;
          }
        };
    var out = new LittleEndianDataOutputStream(sink);
    out.writeInt(42);
    out.flush();
    assertEquals(1, sink.flushes);
    out.close();
    assertTrue(sink.closed);
    assertArrayEquals(hex("2a000000"), sink.toByteArray());
    var source =
        new ByteArrayInputStream(sink.toByteArray()) {
          boolean closed;

          @Override
          public void close() {
            closed = true;
          }
        };
    new LittleEndianDataInputStream(source).close();
    assertTrue(source.closed);
  }
}
