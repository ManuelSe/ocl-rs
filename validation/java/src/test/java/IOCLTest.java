import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.io.StringReadChannel;
import com.actelion.research.util.IOCL;
import java.io.*;
import java.nio.BufferOverflowException;
import java.nio.channels.Channels;
import java.nio.channels.FileChannel;
import java.nio.charset.Charset;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.text.DecimalFormat;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class IOCLTest {
  private static final boolean PIN = true;
  @TempDir Path temp;
  private static final Charset UTF8 = StandardCharsets.UTF_8;

  private static class Source extends ByteArrayInputStream {
    boolean closed;

    Source(byte[] bytes) {
      super(bytes);
    }

    @Override
    public void close() {
      closed = true;
    }

    @Override
    public int read(byte[] buf, int off, int len) {
      return super.read(buf, off, Math.min(7, len));
    }
  }

  private static class Sink extends ByteArrayOutputStream {
    boolean closed;

    @Override
    public void close() {
      closed = true;
    }
  }

  private static class TextSink extends StringWriter {
    boolean closed;

    @Override
    public void close() {
      closed = true;
    }
  }

  @Test
  void borrowedInputs() throws IOException {
    byte[] data = new byte[1025];
    for (int i = 0; i < data.length; i++) data[i] = (byte) i;
    var src = new Source(data);
    var sink = new Sink();
    IOCL.redirect(src, sink);
    assertArrayEquals(data, sink.toByteArray());
    assertFalse(sink.closed);
    assertEquals(PIN, src.closed);
    var second = new Source(data);
    Path dest = temp.resolve("stream");
    IOCL.copy(second, dest.toFile());
    assertArrayEquals(data, Files.readAllBytes(dest));
    assertEquals(PIN, second.closed);
    String text = "Ωx".repeat(513);
    var reader = new StringReader(text);
    var writer = new TextSink();
    IOCL.redirect(reader, writer);
    assertEquals(text, writer.toString());
    assertFalse(writer.closed);
    if (PIN) assertThrows(IOException.class, reader::read);
    else assertEquals(-1, reader.read());
    reader.close();
  }

  @Test
  void failedTransfer() {
    var src = new Source(new byte[] {10, 20, 30});
    var failure = new IOException("full");
    var sink =
        new OutputStream() {
          @Override
          public void write(int value) throws IOException {
            throw failure;
          }
        };
    assertSame(failure, assertThrows(IOException.class, () -> IOCL.redirect(src, sink)));
    assertFalse(src.closed);
  }

  @Test
  void binaryFiles() throws IOException {
    Path a = temp.resolve("a"), b = temp.resolve("b");
    for (int n : new int[] {0, 1, 511, 512, 513, 8193, 0}) {
      byte[] data = new byte[n];
      for (int i = 0; i < n; i++) data[i] = (byte) (i * 73 + 29);
      IOCL.bytesToFile(data, a.toFile());
      assertArrayEquals(data, Files.readAllBytes(a));
      IOCL.copy(a.toFile(), b.toFile());
      assertArrayEquals(data, Files.readAllBytes(b));
      assertArrayEquals(data, IOCL.getBytes(b.toFile()));
    }
  }

  @Test
  void streamBoundary() throws IOException {
    for (int prefix : new int[] {510, 511, 512, 513}) {
      String text = "x".repeat(prefix) + "é!";
      byte[] encoded = text.getBytes();
      String expected = new String(encoded);
      if (PIN && UTF8.equals(Charset.defaultCharset()) && prefix == 511)
        expected = "x".repeat(prefix) + "\ufffd\ufffd!";
      assertEquals(expected, IOCL.streamToString(new ByteArrayInputStream(encoded)));
    }
    var source = new Source("123456é".getBytes());
    String expected =
        PIN && UTF8.equals(Charset.defaultCharset())
            ? "123456\ufffd\ufffd"
            : new String("123456é".getBytes());
    assertEquals(expected, IOCL.streamToString(source));
    assertFalse(source.closed);
  }

  @Test
  void channelEncoding() throws IOException {
    Path path = temp.resolve("channel");
    var io = new IOCL();
    try (var out =
        FileChannel.open(path, StandardOpenOption.CREATE_NEW, StandardOpenOption.WRITE)) {
      io.write2Channel(out, "C");
      assertArrayEquals("C".getBytes(), Files.readAllBytes(path));
      byte[] bytes = "é".getBytes();
      if (PIN && bytes.length > 1) {
        assertThrows(BufferOverflowException.class, () -> io.write2Channel(out, "é"));
        assertEquals(1, out.position());
      } else {
        io.write2Channel(out, "é");
        assertEquals(1 + bytes.length, out.position());
      }
    }
    assertArrayEquals(
        (PIN && "é".getBytes().length > 1 ? "C" : "Cé").getBytes(), Files.readAllBytes(path));
  }

  @Test
  void channelPosition() throws IOException {
    Path path = temp.resolve("lines");
    String first = "c".repeat(2001);
    Files.writeString(path, first + "\n\nlast", UTF8);
    try (var in = FileChannel.open(path)) {
      assertEquals(first, IOCL.readLine(in));
      assertEquals(2002, in.position());
      assertEquals("", IOCL.readLine(in));
      assertEquals(2003, in.position());
      assertEquals("last", IOCL.readLine(in));
      assertEquals("", IOCL.readLine(in));
      assertEquals(2007, in.position());
    }
  }

  @Test
  void lineEndings() throws Exception {
    String data = "CCO\r\n\nβ\nC";
    var src = new Source(data.getBytes(UTF8));
    assertEquals(List.of("CCO", "", "β", "C"), IOCL.readLines2List(src));
    assertFalse(src.closed);
    src.reset();
    assertEquals("CCO\n\nβ\nC", IOCL.read(src));
    assertTrue(src.closed);
    StringReader reader = new StringReader(data);
    assertEquals("CCO\r", IOCL.readLine(reader));
    assertEquals("", IOCL.readLine(reader));
    assertEquals("β", IOCL.readLine(reader));
    assertEquals("C", IOCL.readLine(reader));
    assertEquals("", IOCL.readLine(reader));
    var stream = new Source("header\nBEGIN 2\r\nCO\r\nC".getBytes(UTF8));
    IOCL.skipUntilLineMatchesRegEx(stream, "BEGIN [0-9]");
    assertEquals("CO", IOCL.readLine(stream));
    assertEquals("C", IOCL.readLine(stream));
  }

  @Test
  void tags() throws IOException {
    Path path = temp.resolve("tags");
    String content = "header\nBEGIN 2\r\nCO\nα\n\nEND\ntail";
    Files.writeString(path, content, UTF8);
    var rows = new Vector<String>();
    IOCL.readBetweenTags(path.toString(), "BEGIN [0-9]", "END", rows);
    assertEquals(List.of("CO", "α", ""), rows);
    rows.clear();
    IOCL.readFromTag(path.toString(), "BEGIN [0-9]", rows);
    assertEquals(List.of("CO", "α"), rows);
    try (var reader = IOCL.getBufferedReader(path.toString())) {
      assertEquals(
          List.of("header", "BEGIN 2", "CO", "α", "", "END", "tail"), reader.lines().toList());
    }
    assertNull(IOCL.getBufferedReader(""));
    assertThrows(
        FileNotFoundException.class,
        () -> IOCL.getBufferedReader(temp.resolve("absent").toString()));
  }

  @Test
  void lineFiles() throws IOException {
    File a = temp.resolve("a.smi").toFile(), b = temp.resolve("b.smi").toFile();
    IOCL.write(a, "N");
    IOCL.write(a, "CCO");
    IOCL.write(a.getPath(), "\r\nC");
    assertArrayEquals("CCO\r\nC".getBytes(), Files.readAllBytes(a.toPath()));
    assertEquals("CCO", IOCL.readFirstLine(a));
    assertEquals("CCO\nC", IOCL.read(a));
    IOCL.write(b.getPath(), "O", false);
    IOCL.write(b, "\nF", true);
    try (var writer = IOCL.getBuffWrite(b.getPath(), true)) {
      writer.write("\nCl");
    }
    assertEquals(List.of("O", "F", "Cl", "CCO", "C"), IOCL.readLines2List(List.of(b, a)));
    IOCL.write(b, List.of("N", "", "F"));
    assertArrayEquals("N\n\nF".getBytes(), Files.readAllBytes(b.toPath()));
    assertEquals(List.of("N", "", "F"), IOCL.readLines2List(b));
  }

  @Test
  void numericFiles() throws IOException {
    File f = temp.resolve("numbers").toFile();
    var values = List.of(-12, 0, 2147483647);
    IOCL.writeIntegerList(f, values);
    assertArrayEquals("-12\n0\n2147483647".getBytes(), Files.readAllBytes(f.toPath()));
    assertEquals(values, IOCL.readListInteger(f));
    assertArrayEquals(new int[] {-12, 0, 2147483647}, IOCL.readLines2IntArray(f));
    IOCL.write(f, new int[] {3, -1});
    assertArrayEquals("3\n-1".getBytes(), Files.readAllBytes(f.toPath()));
    double[] numbers = {-0.0, 0.125, -2.5, 1e15};
    IOCL.write(f, numbers);
    assertArrayEquals("-0.0\n0.125\n-2.5\n1.0E15".getBytes(), Files.readAllBytes(f.toPath()));
    assertArrayEquals(numbers, IOCL.readLines2DoubleArray(f));
  }

  @Test
  void textLimits() throws IOException {
    String value = "CCO\n".repeat(257);
    File f = temp.resolve("text").toFile();
    IOCL.stringToFile(value, f);
    assertArrayEquals(value.getBytes(), Files.readAllBytes(f.toPath()));
    assertEquals(value, IOCL.fileToString(f));
    for (int n : new int[] {-1, 0, 1, 511, 512, 513, 2048}) {
      int limit = n <= 0 ? value.length() : Math.min(value.length(), n);
      var reader = new StringReader(value);
      assertEquals(value.substring(0, limit), IOCL.readerToString(reader, n));
      assertEquals(value.substring(limit), IOCL.readerToString(reader));
      assertEquals(value.substring(0, limit), IOCL.fileToString(f, n));
    }
  }

  @Test
  void serializedString() throws Exception {
    Path file = temp.resolve("object");
    byte[] bytes = {(byte) 0xac, (byte) 0xed, 0, 5, 0x74, 0, 3, 67, 67, 79};
    IOCL.saveObject(file.toString(), "CCO");
    assertArrayEquals(bytes, Files.readAllBytes(file));
    assertEquals("CCO", IOCL.loadObject(file.toString()));
  }

  @Test
  void privateDirectories() throws IOException {
    File parent = temp.resolve("nested").resolve("data").toFile();
    IOCL.mkdirs(parent.getPath());
    IOCL.mkdirs(parent);
    assertTrue(IOCL.canWriteAndDeleteInPath(parent));
    try (var paths = Files.list(parent.toPath())) {
      assertEquals(0, paths.count());
    }
    for (String suffix : List.of("run", "run1", "run2")) {
      File created = IOCL.getUniqueDir(parent, "run");
      assertEquals(new File(parent, suffix), created);
      assertTrue(created.isDirectory());
    }
    File first = IOCL.getUniqueDateDir(parent);
    File second = IOCL.getUniqueDateDir(parent);
    File appended = IOCL.getUniqueDateDir(parent, "sample");
    for (File dir : List.of(first, second, appended)) {
      assertTrue(dir.isDirectory());
      assertEquals(parent, dir.getParentFile());
    }
    assertNotEquals(first, second);
    assertTrue(appended.getName().endsWith("sample"));
  }

  @Test
  void pathNames() throws IOException {
    File f = temp.resolve("series.v2.smi").toFile();
    assertEquals("series.v2", IOCL.getBaseName(f));
    assertEquals("series.v2", IOCL.getBaseName(f.getPath()));
    assertEquals(".smi", IOCL.getExtension(f));
    assertEquals("", IOCL.getExtension(temp.resolve("data").toFile()));
    assertEquals(f, IOCL.getUniqueFileName(f));
    Files.createFile(f.toPath());
    String next = "series.v" + new DecimalFormat("0").format(3) + ".smi";
    File proposed = temp.resolve(next).toFile();
    assertEquals(proposed, IOCL.getUniqueFileName(f));
    assertEquals(proposed, IOCL.getUniqueFileName(f, temp.toFile()));
    assertEquals(proposed, IOCL.getUniqueFileName(f.getName(), temp.toString()));
    assertEquals(proposed.getAbsolutePath(), IOCL.getUniqueFileName(f.getAbsolutePath()));
    assertEquals(proposed.getAbsolutePath(), IOCL.getNextFileName(f.getAbsolutePath()));
    assertFalse(proposed.exists());
    assertEquals("sample001", IOCL.next("sample"));
    var format = new DecimalFormat("0000");
    assertEquals("sample" + format.format(1), IOCL.next("sample", format));
    File data = temp.resolve("data.dat").toFile();
    Files.createFile(data.toPath());
    assertEquals(
        "data" + format.format(1) + ".dat",
        IOCL.getUniqueFileName(data, temp.toFile(), format).getName());
  }

  @Test
  void tagChannel() throws Exception {
    var data = new Source("header\r\nBEGIN 1\nβ\nEND 1\n\nlast".getBytes(UTF8));
    var channel = new StringReadChannel(Channels.newChannel(data));
    try {
      StringReadChannel.skipUntilLineMatchesRegEx(channel, "BEGIN [0-9]");
      assertEquals("β", channel.readLine());
      assertEquals("END 1", StringReadChannel.skipUntilLineMatchesRegEx(channel, "END [0-9]", 2));
      assertEquals("", channel.readLine());
      assertTrue(channel.hasMoreLines());
      assertThrows(
          NoSuchFieldException.class,
          () -> StringReadChannel.skipUntilLineMatchesRegEx(channel, "ABSENT", 2));
      assertFalse(channel.hasMoreLines());
      assertNull(channel.readLine());
    } finally {
      channel.finish();
    }
    assertTrue(data.closed);
  }
}
