import static com.actelion.research.chem.io.ParserUtils.*;
import static java.nio.charset.StandardCharsets.US_ASCII;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.CDXParser;
import com.actelion.research.chem.name.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.parallel.Isolated;

@Isolated
class ParserInputTest {
  private static final boolean PIN = true;
  @TempDir Path dir;

  private static String doc(int element) {
    return "<CDXML><page id='1'><fragment id='2'><n id='3' Element='6' p='10 10'/><n id='4'"
        + " Element='"
        + element
        + "' p='30 10'/><b id='5' B='3' E='4'/></fragment></page></CDXML>";
  }

  private static void graph(StereoMolecule m, int z) {
    assertNotNull(m);
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    assertEquals(2, m.getAllAtoms());
    assertEquals(1, m.getAllBonds());
    assertEquals(1, m.getBondOrder(m.getBond(0, 1)));
    assertEquals(6, m.getAtomicNo(0));
    assertEquals(z, m.getAtomicNo(1));
    assertEquals(3, m.getImplicitHydrogens(0));
    assertEquals(9 - z, m.getImplicitHydrogens(1));
    assertEquals(0, m.getAtomCharge(0));
    assertEquals(0, m.getAtomCharge(1));
  }

  @Test
  void localFiles() throws Exception {
    var file = Files.writeString(dir.resolve("plain sample.cdxml"), doc(8));
    assertArrayEquals(doc(8).getBytes(US_ASCII), getURLContentsAsBytes(file.toString()));
    graph(CDXParser.parseFile(file.toString()), 8);
    String uri = file.toUri().toASCIIString();
    assertEquals(new String(Files.readAllBytes(file)), getURLContentsAsString(uri));
    graph(CDXParser.parseFile(uri), 8);
    graph(CDXParser.parseFile(uri + "#example"), 8);
    var missing = dir.resolve("missing.cdxml");
    assertNull(getURLContentsAsBytes(missing.toString()));
    assertNull(getURLContentsAsString(missing.toUri().toASCIIString()));
    assertNull(CDXParser.parseFile(missing.toString()));
  }

  @Test
  void literalFilename() throws Exception {
    var plain = Files.writeString(dir.resolve("sample.cdxml"), doc(8));
    var numbered = Files.writeString(dir.resolve("sample.cdxml#2.cdxml"), doc(7));
    graph(CDXParser.parseFile(plain.toString()), 8);
    graph(CDXParser.parseFile(numbered.toUri().toASCIIString()), 7);
    graph(CDXParser.parseFile(numbered.toUri().toASCIIString() + "#view"), 7);
    graph(CDXParser.parseFile(plain.toUri().toASCIIString() + "#2.cdxml"), 8);
    graph(CDXParser.parseFile(numbered.toString()), PIN ? 8 : 7);
    var encoded = Files.writeString(dir.resolve("sample%2Ecdxml"), doc(7));
    graph(CDXParser.parseFile(encoded.toString()), PIN ? 8 : 7);
    graph(CDXParser.parseFile(encoded.toUri().toASCIIString()), 7);
    Files.delete(numbered);
    var missing = CDXParser.parseFile(numbered.toString());
    if (PIN) graph(missing, 8);
    else assertNull(missing);
  }

  @Test
  void localNames() throws Exception {
    var methanol = Files.writeString(dir.resolve("methanol.cdxml"), doc(8));
    var methylamine = Files.writeString(dir.resolve("methylamine.cdxml"), doc(7));
    var previous = StructureNameResolver.getInstance();
    var calls = new ArrayList<String>();
    try {
      StructureNameResolver.setInstance(
          new IStructureNameResolver() {
            public StereoMolecule resolveLocal(String name) {
              calls.add(name);
              return switch (name) {
                case "methanol" -> CDXParser.parseFile(methanol.toString());
                case "methylamine" -> CDXParser.parseFile(methylamine.toString());
                default -> null;
              };
            }

            public StereoMolecule resolveRemote(String name) {
              throw new AssertionError(name);
            }

            public String[] resolveRemote(String[] names) {
              throw new AssertionError();
            }
          });
      graph(StructureNameResolver.resolveLocal("methylamine"), 7);
      assertNull(StructureNameResolver.resolveLocal("unlisted"));
      graph(StructureNameResolver.resolve("methanol"), 8);
      assertEquals(List.of("methylamine", "unlisted", "methanol"), calls);
    } finally {
      StructureNameResolver.setInstance(previous);
    }
  }

  @Test
  void resource() throws Exception {
    String key = "/resources/cod/bondLengthData.txt";
    try (var stream = StereoMolecule.class.getResourceAsStream(key)) {
      assertNotNull(stream);
      var bytes = getResourceBytes(StereoMolecule.class, key);
      assertArrayEquals(stream.readAllBytes(), bytes);
      var rows = new String(bytes, US_ASCII).lines().toList();
      assertEquals(Integer.parseInt(rows.get(0)), rows.size() - 1);
    }
  }

  private static class Chunks extends ByteArrayInputStream {
    final int chunk;
    boolean closed;

    Chunks(byte[] bytes, int chunk) {
      super(bytes);
      this.chunk = chunk;
    }

    @Override
    public int available() {
      return 0;
    }

    @Override
    public int read(byte[] b, int offset, int len) {
      return super.read(b, offset, Math.min(len, chunk));
    }

    @Override
    public void close() {
      closed = true;
    }
  }

  private static class Output extends ByteArrayOutputStream {
    boolean closed;

    @Override
    public void close() {
      closed = true;
    }
  }

  private static byte[] payload() {
    byte[] data = new byte[5213];
    for (int i = 0; i < data.length; i++) data[i] = (byte) (i * 31 + 17);
    return data;
  }

  @Test
  void streamControls() throws Exception {
    byte[] data = payload();
    for (int n : new int[] {-1, 0, 1, 13, 1023, 1024, 1025, 2048, 4097, data.length, 9000})
      for (int chunk : new int[] {1, 13, 83, 1024, 8192}) {
        int count = n < 0 ? data.length : Math.min(n, data.length);
        var in = new Chunks(data, chunk);
        assertArrayEquals(
            Arrays.copyOf(data, count), getLimitedStreamBytes(in, n, null, false, false));
        assertFalse(in.closed);
        assertArrayEquals(Arrays.copyOfRange(data, count, data.length), in.readAllBytes());
      }
    for (boolean closeInput : List.of(false, true))
      for (boolean closeOutput : List.of(false, true)) {
        for (int n : new int[] {-1, 0, 1, 1024, 2048, 9000}) {
          var in = new Chunks(data, 1024);
          var out = new Output();
          assertNull(getLimitedStreamBytes(in, n, out, closeInput, closeOutput));
          assertEquals(closeInput, in.closed);
          assertEquals(closeOutput, out.closed);
          assertArrayEquals(
              Arrays.copyOf(data, n < 0 ? data.length : Math.min(n, data.length)),
              out.toByteArray());
        }
      }
  }

  @Test
  void outputLimit() throws Exception {
    byte[] data = payload();
    // A short read must not grant the next read a fresh allowance.
    for (int n : new int[] {1, 13, 1023, 1024, 1025, 2048, 4097})
      for (int chunk : new int[] {1, 13, 83, 1024, 8192}) {
        var source = new Chunks(data, chunk);
        var sink = new Output();
        getLimitedStreamBytes(source, n, sink, false, false);
        int packet = Math.min(Math.min(1024, chunk), n);
        int stop = PIN ? ((n + packet - 1) / packet) * packet : n;
        assertArrayEquals(Arrays.copyOf(data, stop), sink.toByteArray());
        assertArrayEquals(Arrays.copyOfRange(data, stop, data.length), source.readAllBytes());
      }
    var plain = new ByteArrayInputStream(data);
    var out = new Output();
    assertNull(getLimitedStreamBytes(plain, 1025, out, false, false));
    int stop = PIN ? 2048 : 1025;
    assertArrayEquals(Arrays.copyOf(data, stop), out.toByteArray());
    assertArrayEquals(Arrays.copyOfRange(data, stop, data.length), plain.readAllBytes());
    byte[] first = doc(7).getBytes(US_ASCII);
    byte[] second = doc(8).getBytes(US_ASCII);
    byte[] pair = (doc(7) + doc(8)).getBytes(US_ASCII);
    assertEquals(152, first.length);
    var in = new Chunks(pair, 83);
    out.reset();
    assertNull(getLimitedStreamBytes(in, first.length, out, false, false));
    assertFalse(in.closed);
    assertFalse(out.closed);
    var rest = in.readAllBytes();
    assertArrayEquals(Arrays.copyOf(pair, PIN ? 166 : 152), out.toByteArray());
    assertArrayEquals(Arrays.copyOfRange(pair, PIN ? 166 : 152, pair.length), rest);
    if (!PIN) {
      assertArrayEquals(first, out.toByteArray());
      assertArrayEquals(second, rest);
      var parser = new CDXParser();
      var m = new StereoMolecule();
      assertTrue(parser.parse(m, out.toByteArray()));
      graph(m, 7);
      var other = new StereoMolecule();
      assertTrue(new CDXParser().parse(other, rest));
      graph(other, 8);
    }
  }
}
