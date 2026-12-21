import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.*;
import com.actelion.research.chem.io.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SDReaderAuditTest {
  @TempDir Path dir;
  private static final String V2 =
      "carbonyl\n  hand\n\n"
          + "  2  1  0  0  0  0  0  0  0  0999 V2000\n"
          + "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
          + "    1.2500    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n"
          + "  1  2  2  0  0  0  0\nM  ISO  1   1  13\nM  END\n";
  private static final String V3 =
      "\n  hand\n\n"
          + "  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 1 0 0 0\n"
          + "M  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 2 N 1.5 0 0 0 CHG=1\nM  V30 END ATOM\n"
          + "M  V30 BEGIN BOND\nM  V30 1 1 1 2\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n";
  private static final String A = ">  <note>\nα\nβ\n\n> <ID>\n001\n\n$$$$\n";
  private static final String B = "> <ID>\n002\n\n>  DT123\n009\n\n$$$$\n";
  private static final String DATA = V2 + A + V3 + B;
  private static final String DWAR = "<datawarrior-fileinfo>\n</datawarrior-fileinfo>\n";
  private static final String TEXT = "key\nfirst\nsecond\n";
  private static final String[] FIELDS = {"DT123", "ID", "note", "missing"};

  static class Tracker extends StringReader {
    int closes;

    Tracker(String text) {
      super(text);
    }

    @Override
    public void close() {
      closes++;
      super.close();
    }
  }

  @Test
  void discovery() {
    for (int n : new int[] {1, 2, 3, Integer.MAX_VALUE}) {
      var stream = new Tracker(DATA);
      var reader = new SDFileParser(stream);
      assertEquals(-1, reader.getRowCount());
      var names = reader.getFieldNames(n);
      assertArrayEquals(
          n == 1 ? new String[] {"note", "ID"} : new String[] {"note", "ID", "DT123"}, names);
      assertArrayEquals(names, reader.getFieldNames());
      assertEquals(n <= 2 ? -1 : 2, reader.getRowCount());
      assertEquals(1, stream.closes);
      assertFalse(reader.next());
    }
  }

  static void graph(StereoMolecule m, boolean first) {
    assertNotNull(m);
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    assertEquals(2, m.getAtoms());
    assertEquals(1, m.getBonds());
    int c = m.getAtomicNo(0) == 6 ? 0 : 1;
    assertEquals(6, m.getAtomicNo(c));
    assertEquals(first ? 8 : 7, m.getAtomicNo(1 - c));
    assertEquals(first ? 13 : 0, m.getAtomMass(c));
    assertEquals(first ? 0 : 1, m.getAtomCharge(1 - c));
    assertEquals(first ? 2 : 1, m.getBondOrder(0));
    assertEquals(first ? 2 : 3, m.getAllHydrogens(c));
  }

  static void rows(SDFileParser reader) {
    assertTrue(reader.isOpen());
    assertArrayEquals(FIELDS, reader.getFieldNames());
    assertEquals(1, reader.getFieldIndex("ID"));
    assertEquals(-1, reader.getFieldIndex("id"));
    assertTrue(reader.next());
    assertEquals(V2, reader.getNextMolFile());
    assertEquals(A, reader.getNextFieldData());
    assertEquals("001", reader.getMoleculeName());
    assertEquals("α\nβ", reader.getFieldData(2));
    assertNull(reader.getFieldData(0));
    var m = reader.getMolecule();
    assertEquals("carbonyl", m.getName());
    graph(m, true);
    String id = reader.getIDCode();
    graph(new IDCodeParser().getCompactMolecule(id, reader.getCoordinates()), true);
    assertTrue(reader.next());
    assertEquals(V3, reader.getNextMolFile());
    assertEquals(B, reader.getNextFieldData());
    assertNull(reader.getFieldData(2));
    assertNull(reader.getFieldData(3));
    assertEquals("009", reader.getFieldData(0));
    String coords = reader.getCoordinates();
    assertNotEquals(id, reader.getIDCode());
    graph(new IDCodeParser().getCompactMolecule(reader.getIDCode(), coords), false);
    graph(reader.getMolecule(), false);
    assertEquals("002", reader.getMolecule().getName());
    assertFalse(reader.next());
    graph(m, true);
  }

  @Test
  void projection() {
    for (String newline : List.of("\n", "\r", "\r\n")) {
      String data = DATA.replace("\n", newline);
      rows(new SDFileParser(new BufferedReader(new StringReader(data)), FIELDS));
      var reader = new SDFileParser(new StringReader(data), new String[] {"ID"});
      assertTrue(reader.next());
      assertTrue(reader.next());
      assertEquals("002", reader.getFieldData(0));
      assertFalse(reader.next());
    }
  }

  private Path archive(String suffix) throws IOException {
    Path file = dir.resolve("mixed" + suffix);
    try (OutputStream out = Files.newOutputStream(file)) {
      byte[] data = ("\ufeff" + DATA).getBytes(UTF_8);
      if (suffix.endsWith(".gz")) {
        try (var zip = new GZIPOutputStream(out)) {
          zip.write(data);
        }
      } else if (suffix.endsWith(".zip")) {
        try (var zip = new ZipOutputStream(out)) {
          zip.putNextEntry(new ZipEntry("one.sdf"));
          zip.write(data);
          zip.putNextEntry(new ZipEntry("two.sdf"));
          zip.write(data);
        }
      } else out.write(data);
    }
    return file;
  }

  @Test
  void fileControls() throws Exception {
    for (String suffix : List.of(".sdf", ".sdf.gz", ".sdf.zip")) {
      Path p = archive(suffix);
      assertArrayEquals(
          new String[] {"note", "ID", "DT123"}, new SDFileParser(p.toFile()).getFieldNames());
      assertArrayEquals(
          new String[] {"note", "ID", "DT123"}, new SDFileParser(p.toString()).getFieldNames());
      rows(new SDFileParser(p.toFile(), FIELDS));
      rows(new SDFileParser(p.toString(), FIELDS));
    }
    rows(new SDFileParser(new StringReader(DATA), FIELDS));
    var plain =
        assertInstanceOf(
            SDFileParser.class,
            CompoundFileParser.createParser(dir.resolve("mixed.sdf").toString()));
    assertTrue(plain.next());
    graph(plain.getMolecule(), true);
    plain.close();
    assertNull(CompoundFileParser.createParser(dir.resolve("absent.sdf").toString()));
    var dwar = Files.writeString(dir.resolve("test.dwar"), DWAR + TEXT);
    var nativeReader =
        assertInstanceOf(DWARFileParser.class, CompoundFileParser.createParser(dwar.toString()));
    assertTrue(nativeReader.next());
    assertEquals("first", nativeReader.getFieldData(0));
    nativeReader.close();
  }

  @Test
  void compressedFactory() throws Exception {
    for (String suffix : List.of(".sdf.gz", ".sdf.zip")) {
      Path p = archive(suffix);
      assertThrows(NullPointerException.class, () -> CompoundFileParser.createParser(p.toString()));
    }
    for (String name :
        List.of("missing.sdf.gz", "missing.sdf.zip", "unknown", "bad.xyz", "sample.csv")) {
      String path = dir.resolve(name).toString();
      assertThrows(NullPointerException.class, () -> CompoundFileParser.createParser(path));
    }
  }

  @Test
  void knownDescriptor() {
    var p = new SDFileParser(new StringReader(DATA), FIELDS);
    assertNull(p.getDescriptorHandlerFactory());
    assertTrue(p.next());
    assertNull(p.getDescriptor("FragFp"));
    var factory = DescriptorHandlerStandard2DFactory.getFactory();
    p.setDescriptorHandlerFactory(factory);
    assertSame(factory, p.getDescriptorHandlerFactory());
    var first = assertInstanceOf(long[].class, p.getDescriptor("FragFp"));
    assertEquals(8, first.length);
    assertTrue(p.next());
    var second = assertInstanceOf(long[].class, p.getDescriptor("FragFp"));
    assertFalse(Arrays.equals(first, second));
    p.close();
  }

  @Test
  void unsetStereoFlag() {
    var source = new SmilesParser().parseMolecule("F[C@](Cl)(Br)I");
    String[] lines = new MolfileCreator(source).getMolfile().split("\n", -1);
    assertEquals("  1", lines[3].substring(12, 15));
    lines[3] = lines[3].substring(0, 12) + "  0" + lines[3].substring(15);
    String data = String.join("\n", lines) + "$$$$\n";
    for (boolean assume : new boolean[] {false, true}) {
      var p = new SDFileParser(new StringReader(data));
      p.setAssumeChiralTrue(assume);
      assertTrue(p.next());
      var m = p.getMolecule();
      m.ensureHelperArrays(Molecule.cHelperCIP);
      assertEquals(assume ? Molecule.cESRTypeAbs : Molecule.cESRTypeAnd, m.getAtomESRType(1));
      assertEquals(assume, m.getIDCode().equals(source.getIDCode()));
      p.close();
    }
  }

  private static DWARFileParser storedDescriptor() {
    var source = new SmilesParser().parseMolecule("CCO");
    var handler = new DescriptorHandlerLongFFP512();
    String data =
        DWAR
            + "<column properties>\n<columnName=\"Structure\">\n"
            + "<columnProperty=\"specialType\tidcode\">\n<columnName=\"index\">\n"
            + "<columnProperty=\"specialType\tFragFp\">\n<columnProperty=\"parent\tStructure\">\n"
            + "<columnProperty=\"version\t"
            + handler.getVersion()
            + "\">\n</column properties>\n"
            + "Structure\tindex\n"
            + source.getIDCode()
            + "\t"
            + handler.encode(handler.createDescriptor(source))
            + "\n";
    var p = new DWARFileParser(new StringReader(data));
    assertTrue(p.next());
    assertNotNull(p.getIndex());
    assertArrayEquals(handler.createDescriptor(source), (long[]) p.getDescriptor("FragFp"));
    return p;
  }

  @Test
  void missingHandler() {
    var stored = storedDescriptor();
    stored.setDescriptorHandlerFactory(
        new DescriptorHandlerStandard2DFactory() {
          @Override
          public DescriptorHandler getDefaultDescriptorHandler(String name) {
            return null;
          }
        });
    assertThrows(NullPointerException.class, () -> stored.getDescriptor("FragFp"));
    assertThrows(NullPointerException.class, () -> stored.getDescriptor(null));
    stored.close();
    var p = new SDFileParser(new StringReader(DATA), FIELDS);
    assertTrue(p.next());
    for (var f :
        List.of(new DescriptorHandlerStandard2DFactory(), new DescriptorHandlerStandardFactory())) {
      p.setDescriptorHandlerFactory(f);
      for (String name : new String[] {"unknown", null}) {
        assertNull(f.getDefaultDescriptorHandler(name));
        assertThrows(NullPointerException.class, () -> p.getDescriptor(name));
      }
      assertNotNull(p.getDescriptor("FragFp"));
    }
    p.close();
  }

  @Test
  void closeState() {
    for (boolean early : new boolean[] {true, false}) {
      for (boolean nativeFile : new boolean[] {true, false}) {
        var stream = new Tracker(nativeFile ? DWAR + TEXT : DATA);
        CompoundFileParser p =
            nativeFile ? new DWARFileParser(stream) : new SDFileParser(stream, FIELDS);
        assertTrue(p.isOpen());
        assertTrue(p.next());
        if (early) p.close();
        else {
          assertTrue(p.next());
          assertFalse(p.next());
        }
        assertEquals(1, stream.closes);
        assertTrue(p.isOpen()); // closed SD or DWAR
        assertFalse(p.next());
        p.close();
        assertEquals(1, stream.closes);
      }
    }
    var scan = new SDFileParser(new StringReader(DATA));
    scan.getFieldNames();
    assertTrue(scan.isOpen()); // closed after scan
    var stream = new Tracker(TEXT);
    var legacy = new ODEFileParser(stream);
    assertFalse(legacy.isOpen()); // open ODE
    assertTrue(legacy.next());
    legacy.close();
    assertEquals(0, stream.closes); // ignored ODE close
    assertTrue(legacy.next()); // reads after close
    assertFalse(legacy.next());
    assertEquals(1, stream.closes);
  }
}
