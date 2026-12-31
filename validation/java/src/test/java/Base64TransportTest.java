import static java.nio.charset.StandardCharsets.US_ASCII;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.Base64;
import java.io.*;
import java.nio.ByteBuffer;
import java.nio.CharBuffer;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Base64TransportTest {
  @TempDir Path dir;

  private static byte[] payload(int size) {
    byte[] data = new byte[size];
    for (int i = 0; i < size; i++) data[i] = (byte) (251 + 37 * i);
    return data;
  }

  @Test
  void binarySlices() throws Exception {
    assertEquals("Zg==", Base64.encodeBytes(new byte[] {'f'}));
    assertEquals("Zm8=", Base64.encodeBytes(new byte[] {'f', 'o'}));
    assertEquals("Zm9v", Base64.encodeBytes(new byte[] {'f', 'o', 'o'}));
    for (int n : new int[] {0, 1, 2, 3, 4, 55, 56, 57, 58, 256, 4097}) {
      byte[] input = payload(n + 3), snapshot = input.clone();
      byte[] body = Arrays.copyOfRange(input, 1, 1 + n);
      String expected = java.util.Base64.getEncoder().encodeToString(body);
      byte[] encoded = expected.getBytes(US_ASCII);
      assertEquals(expected, Base64.encodeBytes(input, 1, n));
      assertArrayEquals(encoded, Base64.encodeBytesToBytes(body));
      assertArrayEquals(encoded, Base64.encodeBytesToBytes(input, 1, n, Base64.NO_OPTIONS));
      assertArrayEquals(body, Base64.decode(encoded));
      assertArrayEquals(
          body,
          Base64.decode(
              ("!" + expected + "!").getBytes(US_ASCII), 1, encoded.length, Base64.NO_OPTIONS));
      assertArrayEquals(body, Base64.decode(expected));
      assertArrayEquals(snapshot, input);
    }
  }

  @Test
  void alphabetsAndFolding() throws Exception {
    byte[] extremes = {(byte) 0xfb, (byte) 0xff, (byte) 0xff, 0, 0, 0};
    // Six-bit indices 62,63,63,63 and 0,0,0,0.
    assertEquals("+///AAAA", Base64.encodeBytes(extremes));
    assertEquals("-___AAAA", Base64.encodeBytes(extremes, Base64.URL_SAFE));
    assertEquals("yzzz----", Base64.encodeBytes(extremes, Base64.ORDERED));
    assertArrayEquals(extremes, Base64.decode("yzzz----", Base64.ORDERED));
    assertArrayEquals(extremes, Base64.decode("-___AAAA", Base64.URL_SAFE));
    byte[] data = payload(173);
    String url = java.util.Base64.getUrlEncoder().encodeToString(data);
    assertEquals(url, Base64.encodeBytes(data, 0, data.length, Base64.URL_SAFE));
    assertArrayEquals(data, Base64.decode(url, Base64.URL_SAFE));
    String wrapped = java.util.Base64.getMimeEncoder(76, new byte[] {'\n'}).encodeToString(data);
    assertEquals(wrapped, Base64.encodeBytes(data, Base64.DO_BREAK_LINES));
    assertArrayEquals(data, Base64.decode(" \t" + wrapped + "\r\n"));
  }

  @Test
  void bufferWindows() {
    byte[] data = payload(8);
    ByteBuffer src = ByteBuffer.wrap(data, 1, 5).asReadOnlyBuffer();
    byte[] expected = java.util.Base64.getEncoder().encode(Arrays.copyOfRange(data, 1, 6));
    ByteBuffer out = ByteBuffer.allocateDirect(10);
    out.put((byte) 42);
    Base64.encode(src, out);
    assertEquals(6, src.position());
    assertEquals(9, out.position());
    assertEquals(42, out.get(0));
    assertEquals(0, out.get(9));
    byte[] actual = new byte[8];
    out.get(1, actual);
    assertArrayEquals(expected, actual);
    CharBuffer chars = CharBuffer.allocate(10);
    chars.put('!');
    Base64.encode(src.position(1), chars);
    assertEquals(6, src.position());
    assertEquals(9, chars.position());
    assertEquals("!" + new String(expected, US_ASCII), chars.flip().toString());
  }

  @Test
  void streamBoundaries() throws Exception {
    byte[] body = payload(58);
    byte[] ascii = java.util.Base64.getEncoder().encode(body);
    try (var in = new Base64.InputStream(new ByteArrayInputStream(ascii))) {
      assertEquals(body[0] & 255, in.read());
      byte[] rest = new byte[body.length + 1];
      assertEquals(body.length - 1, in.read(rest, 1, body.length));
      assertEquals(0, rest[0]);
      assertEquals(0, rest[body.length]);
      assertArrayEquals(
          Arrays.copyOfRange(body, 1, body.length), Arrays.copyOfRange(rest, 1, body.length));
      assertEquals(-1, in.read());
      assertEquals(-1, in.read(rest, 0, 1));
    }
    try (var in =
        new Base64.InputStream(
            new ByteArrayInputStream(body), Base64.ENCODE | Base64.DO_BREAK_LINES)) {
      assertArrayEquals(
          java.util.Base64.getMimeEncoder(76, new byte[] {'\n'}).encode(body), in.readAllBytes());
    }
    var raw = new ByteArrayOutputStream();
    try (var out = new Base64.OutputStream(raw, Base64.DECODE)) {
      out.write(ascii, 0, 3);
      out.write('\n');
      out.write(ascii, 3, ascii.length - 3);
    }
    assertArrayEquals(body, raw.toByteArray());
  }

  @Test
  void partialGroups() throws Exception {
    var bytes = new ByteArrayOutputStream();
    var out = new Base64.OutputStream(bytes);
    try {
      out.write('f');
      assertEquals(0, bytes.size());
      out.suspendEncoding();
      assertEquals("Zg==", bytes.toString(US_ASCII));
      out.write(':');
      out.write("!a!".getBytes(US_ASCII), 1, 1);
      out.resumeEncoding();
      out.write("fo".getBytes(US_ASCII), 0, 2);
      out.flushBase64();
      out.flushBase64();
      assertEquals("Zg==:aZm8=", bytes.toString(US_ASCII));
      out.write('x');
    } finally {
      out.close();
    }
    assertEquals("Zg==:aZm8=eA==", bytes.toString(US_ASCII));
  }

  @Test
  void gzip() throws Exception {
    byte[] input = payload(4114);
    byte[] expected = Arrays.copyOfRange(input, 1, 4112);
    String text = Base64.encodeBytes(input, 1, expected.length, Base64.GZIP);
    byte[] compressed = java.util.Base64.getDecoder().decode(text);
    try (var in = new GZIPInputStream(new ByteArrayInputStream(compressed))) {
      assertArrayEquals(expected, in.readAllBytes());
    }
    assertArrayEquals(compressed, Base64.decode(text, Base64.DONT_GUNZIP));
    assertArrayEquals(compressed, Base64.decode(text.getBytes(US_ASCII)));
    var bytes = new ByteArrayOutputStream();
    try (var out = new GZIPOutputStream(bytes)) {
      out.write(expected);
    }
    assertArrayEquals(
        expected, Base64.decode(java.util.Base64.getEncoder().encodeToString(bytes.toByteArray())));
  }

  @Test
  void localObjects() throws Exception {
    int[] data = {0, 1, -1, Integer.MIN_VALUE, Integer.MAX_VALUE};
    var bytes = new ByteArrayOutputStream();
    try (var out = new ObjectOutputStream(bytes)) {
      out.writeObject(data);
    }
    // Only trusted, in-memory fixtures are deserialized.
    String text = java.util.Base64.getEncoder().encodeToString(bytes.toByteArray());
    assertEquals(text, Base64.encodeObject(data));
    assertArrayEquals(data, (int[]) Base64.decodeToObject(text));
    assertArrayEquals(
        data, (int[]) Base64.decodeToObject(text, Base64.NO_OPTIONS, getClass().getClassLoader()));
    String compressed = Base64.encodeObject(data, Base64.GZIP);
    try (var in =
        new GZIPInputStream(
            new ByteArrayInputStream(java.util.Base64.getDecoder().decode(compressed)))) {
      assertArrayEquals(bytes.toByteArray(), in.readAllBytes());
    }
  }

  @Test
  void fileTransfers() throws Exception {
    Path raw = dir.resolve("raw"), coded = dir.resolve("encoded"), copy = dir.resolve("copy");
    for (int size : new int[] {8194, 8195, 4095, 0}) {
      byte[] data = payload(size);
      String text = java.util.Base64.getEncoder().encodeToString(data);
      Files.write(raw, data);
      assertEquals(text, Base64.encodeFromFile(raw.toString()));
      Base64.encodeFileToFile(raw.toString(), coded.toString());
      assertEquals(text, Files.readString(coded, US_ASCII));
      Base64.decodeFileToFile(coded.toString(), copy.toString());
      assertArrayEquals(data, Files.readAllBytes(copy));
      Files.delete(coded);
      Base64.encodeToFile(data, coded.toString());
      assertEquals(text, Files.readString(coded, US_ASCII));
      assertArrayEquals(data, Base64.decodeFromFile(coded.toString()));
      Files.delete(copy);
      Base64.decodeToFile(text, copy.toString());
      assertArrayEquals(data, Files.readAllBytes(copy));
    }
  }

  @Test
  void invalidInputs() throws Exception {
    assertThrows(NullPointerException.class, () -> Base64.encodeObject(null));
    assertThrows(NullPointerException.class, () -> Base64.decode((String) null));
    assertThrows(IllegalArgumentException.class, () -> Base64.encodeBytes(payload(4), -1, 1));
    assertThrows(IllegalArgumentException.class, () -> Base64.encodeBytes(payload(4), 1, -1));
    assertThrows(IllegalArgumentException.class, () -> Base64.encodeBytes(payload(4), 2, 3));
    assertThrows(IllegalArgumentException.class, () -> Base64.decode(payload(4), 1, 4, 0));
    assertThrows(IllegalArgumentException.class, () -> Base64.decode("Zg"));
    assertThrows(IOException.class, () -> Base64.decode("Z!AA"));
    try (var in = new Base64.InputStream(new ByteArrayInputStream("Zg=".getBytes(US_ASCII)))) {
      assertThrows(IOException.class, in::read);
    }
    assertThrows(
        IOException.class,
        () -> {
          try (var out = new Base64.OutputStream(new ByteArrayOutputStream(), Base64.DECODE)) {
            out.write("Zg=".getBytes(US_ASCII), 0, 3);
          }
        });
  }
}
