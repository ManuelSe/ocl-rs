import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.*;
import com.actelion.research.chem.name.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.function.Consumer;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.parallel.Isolated;
import org.xml.sax.*;
import org.xml.sax.helpers.*;

@Isolated
class FormatCallbackTest {
  @TempDir Path dir;

  private static final String DRAWING =
      """
      <CDXML><page id="1"><fragment id="2">
      <n id="3" p="0 0" Element="6" isotope="13"><t><s>¹³</s><s>C&amp;<![CDATA[β]]></s></t></n>
      <n id="4" p="30 0" Element="8" Charge="-1"/>
      <b id="5" B="3" E="4" Order="1"/>
      </fragment></page></CDXML>
      """;

  // Supply deterministic SAX events through the reader's own handler binding.
  private static final class Probe extends CDXParser {
    final Consumer<XmlReader.XmlHandler> replay;
    final List<String> text = new ArrayList<>(), points = new ArrayList<>();
    int ends;

    Probe(Consumer<XmlReader.XmlHandler> replay) {
      this.replay = replay;
    }

    @Override
    protected void processXml(Object sax) throws Exception {
      if (replay == null) super.processXml(sax);
      else
        super.processXml(
            new XMLFilterImpl((XMLReader) sax) {
              @Override
              public void parse(InputSource in) {
                replay.accept((XmlReader.XmlHandler) getContentHandler());
              }
            });
    }

    @Override
    public void endDocument() {
      super.endDocument();
      ends++;
    }

    @Override
    public void setKeepChars(boolean on) {
      if (!on && keepChars) text.add(chars.toString());
      super.setKeepChars(on);
    }

    @Override
    public void handleCoordinates(Map<String, String> attrs) {
      points.add(attrs.get("p"));
      super.handleCoordinates(attrs);
    }
  }

  private static void start(XmlReader.XmlHandler h, String name, String... kv) {
    var attrs = new AttributesImpl();
    for (int i = 0; i < kv.length; i += 2) attrs.addAttribute("", kv[i], kv[i], "CDATA", kv[i + 1]);
    h.startElement("urn:fixture", name, "d:" + name, attrs);
  }

  private static void end(XmlReader.XmlHandler h, String name) {
    h.endElement("urn:fixture", name, "d:" + name);
  }

  private static void events(XmlReader.XmlHandler h) {
    h.startDocument();
    start(h, "CDXML");
    start(h, "page", "id", "1");
    start(h, "fragment", "id", "2");
    start(h, "n", "id", "3", "p", "0 0", "Element", "6", "isotope", "13");
    start(h, "t");
    for (String s : List.of("¹³", "C&β")) {
      start(h, "s");
      for (char c : s.toCharArray()) h.characters(new char[] {'!', c, '?'}, 1, 1);
      end(h, "s");
    }
    end(h, "t");
    end(h, "n");
    h.characters(new char[] {' '}, 0, 1);
    start(h, "n", "id", "4", "p", "30 0", "Element", "8", "Charge", "-1");
    end(h, "n");
    start(h, "b", "id", "5", "B", "3", "E", "4", "Order", "1");
    end(h, "b");
    end(h, "fragment");
    end(h, "page");
    end(h, "CDXML");
    h.endDocument();
  }

  private static void methoxide(StereoMolecule m) {
    assertEquals(2, m.getAllAtoms());
    assertEquals(1, m.getAllBonds());
    int c = m.getAtomicNo(0) == 6 ? 0 : 1, o = 1 - c;
    assertEquals(6, m.getAtomicNo(c));
    assertEquals(8, m.getAtomicNo(o));
    assertEquals(13, m.getAtomMass(c));
    assertEquals(0, m.getAtomMass(o));
    assertEquals(0, m.getAtomCharge(c));
    assertEquals(-1, m.getAtomCharge(o));
    assertEquals(1, m.getBondOrder(0));
    assertTrue(m.getAtomX(c) < m.getAtomX(o));
    assertEquals(m.getAtomY(c), m.getAtomY(o), 1e-9);
  }

  @Test
  void xmlCallbacks() throws Exception {
    Path file = Files.writeString(dir.resolve("drawing.cdxml"), DRAWING);
    methoxide(CDXParser.parseFile(file.toString()));
    for (Probe p : List.of(new Probe(null), new Probe(FormatCallbackTest::events))) {
      var m = new StereoMolecule();
      assertTrue(p.parse(m, Files.readString(file)));
      methoxide(m);
      assertEquals(List.of("¹³", "C&β"), p.text);
      assertEquals(List.of("0 0", "30 0"), p.points);
      assertEquals(1, p.ends);
    }
  }

  private static String sd(String id, String symbol, String note) {
    return "title\n  hand\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n"
        + "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
        + "    1.2500    0.0000    0.0000 "
        + symbol
        + "   0  0  0  0  0  0  0  0  0  0  0  0\n"
        + "  1  2  1  0  0  0  0\nM  ISO  1   1  13\nM  END\n> <ID>\n"
        + id
        + "\n\n> <Note>\n"
        + note
        + "\n\n$$$$\n";
  }

  @Test
  void compoundRows() throws Exception {
    var sd =
        Files.writeString(
            dir.resolve("pair.sdf"), sd("007", "O", "one\ntwo") + sd("008", "N", "next"));
    var dw = dir.resolve("pair.dwar");
    try (var out = Files.newBufferedWriter(dw)) {
      var creator = new DWARFileCreator(out);
      int st = creator.addStructureColumn("Structure", "ID"),
          id = creator.addAlphanumericalColumn("ID"),
          note = creator.addAlphanumericalColumn("Note");
      int xy = creator.add2DCoordinatesColumn(st);
      creator.writeHeader(2);
      for (int i = 0; i < 2; i++) {
        creator.setRowStructure(
            new SmilesParser().parseMolecule(i == 0 ? "[13CH3]O" : "[13CH3]N"), st, xy);
        creator.setRowValue(i == 0 ? "007" : "008", id);
        creator.setRowValue(i == 0 ? "one\ntwo" : "next", note);
        creator.writeCurrentRow();
      }
      creator.writeEnd();
    }
    for (Path file : List.of(sd, dw)) {
      CompoundFileParser reader = CompoundFileParser.createParser(file.toString());
      try {
        assertArrayEquals(new String[] {"ID", "Note"}, reader.getFieldNames());
        assertEquals(2, reader.getRowCount());
        if (reader instanceof SDFileParser) {
          String[] fields = reader.getFieldNames();
          assertFalse(reader.next());
          reader.close();
          reader = new SDFileParser(file.toString(), fields);
        }
        for (int i = 0; i < 2; i++) {
          assertTrue(reader.next());
          String id = i == 0 ? "007" : "008";
          assertEquals(id, reader.getFieldData(0));
          assertEquals(id, reader.getMoleculeName());
          assertEquals(i == 0 ? "one\ntwo" : "next", reader.getFieldData(1));
          var mol = reader.getMolecule();
          assertEquals(file.equals(sd) ? "title" : id, mol.getName());
          assertEquals(2, mol.getAllAtoms());
          assertEquals(1, mol.getAllBonds());
          int c = mol.getAtomicNo(0) == 6 ? 0 : 1;
          assertEquals(6, mol.getAtomicNo(c));
          assertEquals(13, mol.getAtomMass(c));
          assertEquals(i == 0 ? 8 : 7, mol.getAtomicNo(1 - c));
          assertEquals(1, mol.getBondOrder(0));
        }
        assertFalse(reader.next());
      } finally {
        reader.close();
      }
    }
  }

  private static final String MOL2 =
      """
      @<TRIPOS>MOLECULE
      alcohol
      2 1
      SMALL
      NO_CHARGES
      @<TRIPOS>ATOM
      1 C1 1.25 0.00 0.00 C.3 1 RES 0
      2 O1 2.65 0.00 0.00 O.3 1 RES 0
      @<TRIPOS>BOND
      1 1 2 1
      """;

  @Test
  void groupWriters() throws Exception {
    var file =
        Files.writeString(
            dir.resolve("pair.mol2"),
            MOL2 + MOL2.replace("alcohol", "amine").replace("O1", "N1").replace("O.3", "N.3"));
    AbstractParser parser = new Mol2FileParser();
    List<Molecule3D> rows;
    try (var in = Files.newBufferedReader(file)) {
      rows = parser.loadGroup(file.toString(), in, -1, -1);
    }
    assertEquals(2, rows.size());
    for (int i = 0; i < 2; i++) {
      var m = rows.get(i);
      assertEquals(i == 0 ? "alcohol" : "amine", m.getName());
      assertEquals(2, m.getAllAtoms());
      assertEquals(1, m.getAllBonds());
      assertEquals(6, m.getAtomicNo(0));
      assertEquals(i == 0 ? 8 : 7, m.getAtomicNo(1));
      assertEquals(1, m.getBondOrder(0));
      assertEquals(1.4, m.getAtomX(1) - m.getAtomX(0), 1e-6);
      m.ensureHelperArrays(Molecule.cHelperRings);
    }
    var singles = new StringWriter();
    var group = new StringWriter();
    for (var m : rows) parser.save(m, singles);
    parser.save(rows, group);
    assertEquals(singles.toString(), group.toString());
    var lines = group.toString().lines().map(String::trim).toList();
    assertEquals(2, Collections.frequency(lines, "@<TRIPOS>MOLECULE"));
    assertTrue(lines.indexOf("alcohol") >= 0 && lines.indexOf("alcohol") < lines.indexOf("amine"));
    assertEquals(
        List.of("C1", "O1", "C1", "N1"),
        lines.stream()
            .filter(s -> s.matches("[12]\\s+[CON]1\\s+.*"))
            .map(s -> s.split("\\s+")[1])
            .toList());
    assertEquals(2, lines.stream().filter(s -> s.matches("1\\s+1\\s+2\\s+1")).count());

    // A read-only parser must report an unsupported save before any partial record.
    AbstractParser readOnly =
        new AbstractParser() {
          @Override
          public List<Molecule3D> loadGroup(String name, Reader in, int from, int to)
              throws Exception {
            return parser.loadGroup(name, in, from, to);
          }
        };
    var writer = new StringWriter();
    writer.write("prefix");
    readOnly.save(List.of(), writer);
    assertThrows(IllegalAccessError.class, () -> readOnly.save(rows, writer));
    assertThrows(IllegalAccessError.class, () -> readOnly.save(List.of(rows.get(0)), writer));
    assertEquals("prefix", writer.toString());
  }

  @Test
  void explicitNameSource() {
    var previous = StructureNameResolver.getInstance();
    var ordinary = new SmilesParser().parseMolecule("CO");
    var labeled = new SmilesParser().parseMolecule("[13CH3]O");
    List<String> calls = new ArrayList<>();
    IStructureNameResolver fake =
        new IStructureNameResolver() {
          public StereoMolecule resolveLocal(String name) {
            calls.add("local");
            return "sample".equals(name) ? ordinary : null;
          }

          public StereoMolecule resolveRemote(String name) {
            calls.add("single");
            return "sample".equals(name) ? labeled : null;
          }

          public String[] resolveRemote(String[] names) {
            calls.add("batch");
            return Arrays.stream(names)
                .map(name -> "sample".equals(name) ? labeled.getIDCode() : null)
                .toArray(String[]::new);
          }
        };
    String[] names = {"unknown", "sample", "unknown"};
    try {
      StructureNameResolver.setInstance(null);
      assertNull(StructureNameResolver.resolveRemote("sample"));
      StructureNameResolver.setInstance(fake);
      assertSame(fake.resolveLocal("sample"), StructureNameResolver.resolve("sample"));
      assertSame(fake.resolveRemote("sample"), StructureNameResolver.resolveRemote("sample"));
      assertArrayEquals(fake.resolveRemote(names), StructureNameResolver.resolveRemote(names));
      assertEquals(List.of("local", "local", "single", "single", "batch", "batch"), calls);
      assertNotEquals(ordinary.getIDCode(), labeled.getIDCode());
      assertArrayEquals(
          new String[] {null, labeled.getIDCode(), null},
          StructureNameResolver.resolveRemote(names));
    } finally {
      StructureNameResolver.setInstance(previous);
    }
  }
}
