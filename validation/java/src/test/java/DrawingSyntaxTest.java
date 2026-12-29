import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.*;
import com.actelion.research.chem.name.*;
import java.io.*;
import java.nio.*;
import java.util.*;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.Isolated;
import org.w3c.dom.*;
import org.xml.sax.*;
import org.xml.sax.helpers.DefaultHandler;

@Isolated
class DrawingSyntaxTest {
  private static final boolean PIN = true;

  private static void text(ByteBuffer b, int tag, String s) {
    byte[] bytes = s.getBytes(UTF_8);
    b.putShort((short) tag).putShort((short) (2 + bytes.length)).putShort((short) 0).put(bytes);
  }

  private static String converted(String warning, String label) throws Exception {
    var b = ByteBuffer.allocate(512).order(ByteOrder.LITTLE_ENDIAN);
    b.putLong(0x3030313044436a56L).putInt(0x01020304).putLong(0).putLong(0);
    b.putShort((short) 0x8001).putInt(1).putShort((short) 0x8003).putInt(2);
    for (int id = 3; id <= 4; id++) {
      b.putShort((short) 0x8004).putInt(id);
      b.putInt(0x00020402).putShort((short) (id == 3 ? 6 : 8));
      b.putInt(0x00080200).putInt(12 << 16).putInt((id == 3 ? 10 : 30) << 16);
      if (id == 3) {
        b.putInt(0x00020420).putShort((short) 13);
        text(b, 0x0010, warning);
        b.putShort((short) 0x8006).putInt(6);
        text(b, 0x0700, label);
        b.putShort((short) 0);
      }
      b.putShort((short) 0);
    }
    b.putShort((short) 0x8005).putInt(5);
    b.putInt(0x00040604).putInt(3).putInt(0x00040605).putInt(4);
    b.putInt(0x00020600).putShort((short) 1).putLong(0);
    var xml = CDX2CDXML.fromCDX(Arrays.copyOf(b.array(), b.position()));
    assertTrue(xml.startsWith("<?xml version=\"1.0\"?>\n<!DOCTYPE CDXML "));
    // Keep only the in-memory root. No external document type is needed.
    return xml.substring(xml.indexOf("<CDXML"));
  }

  private static Document document(String body) throws Exception {
    var reader = DocumentBuilderFactory.newInstance().newDocumentBuilder();
    reader.setErrorHandler(new DefaultHandler());
    return reader.parse(new InputSource(new StringReader(body)));
  }

  private static void checkDrawing(String body, String warning, String label) throws Exception {
    Document doc = document(body);
    var atom = (Element) doc.getElementsByTagName("n").item(0);
    assertEquals(warning, atom.getAttribute("Warning"));
    assertEquals(label, atom.getElementsByTagName("s").item(0).getTextContent());
    var m = new StereoMolecule();
    var issues = new ArrayList<String>();
    var parser =
        new CDXParser() {
          @Override
          public void warn(String msg) {
            issues.add(msg);
          }
        };
    assertTrue(parser.parse(m, body));
    assertEquals(List.of("Warning: " + label + " " + warning), issues);
    assertEquals(2, m.getAllAtoms());
    assertEquals(1, m.getAllBonds());
    assertEquals(warning.contains("valence") ? 6 : 0, m.getAtomicNo(0));
    assertEquals(13, m.getAtomMass(0));
    assertEquals(8, m.getAtomicNo(1));
    assertEquals(1, m.getBondOrder(0));
    assertEquals(
        warning.contains("valence") ? 1.45 : 1.0, Math.abs(m.getAtomX(0) - m.getAtomX(1)), 1e-12);
    assertEquals(m.getAtomY(0), m.getAtomY(1));
  }

  @Test
  void plainDrawing() throws Exception {
    for (String label : List.of("C", "C & D", "C < D", "C & ]]> D", "α")) {
      checkDrawing(converted("valence", label), "valence", label);
    }
    checkDrawing(converted("unrecognized", "C"), "unrecognized", "C");
    var header = new StringBuffer();
    CDX2CDXML.openDocument(header);
    assertEquals("<?xml version=\"1.0\"?>\n", header.toString());
    assertEquals("", new CDX2CDXML().toString());
  }

  @Test
  void attributeText() throws Exception {
    for (String warning : List.of("valence < 2", "valence & charge", "C & O", "check \"C\"")) {
      var body = converted(warning, "C");
      if (PIN) assertThrows(SAXParseException.class, () -> document(body));
      else checkDrawing(body, warning, "C");
    }
  }

  @Test
  void attributeFidelity() throws Exception {
    var examples =
        Map.of(
            "β carbon",
            "\\u03b2 carbon",
            "C\\O",
            "C\\\\O",
            "line\ntwo",
            "line\\ntwo",
            "x\ty",
            "x\\ty",
            "a\rb",
            "a\\rb");
    for (String warning : examples.keySet()) {
      String body = converted(warning, "C");
      if (PIN) {
        var atom = (Element) document(body).getElementsByTagName("n").item(0);
        assertEquals(examples.get(warning), atom.getAttribute("Warning"));
      } else checkDrawing(body, warning, "C");
    }
  }

  @Test
  void textBoundary() throws Exception {
    String label = "A]]>B";
    String body = converted("valence", label);
    if (PIN) assertThrows(SAXParseException.class, () -> document(body));
    else checkDrawing(body, "valence", label);
  }

  @Test
  void publicEscapes() throws Exception {
    assertEquals("\"\"", CDX2CDXML.esc(null));
    assertEquals("\"\"", CDX2CDXML.esc(""));
    assertEquals("\"C\\\\O\\t\\r\\n\\\"B\"", CDX2CDXML.esc("C\\O\t\r\n\"B"));
    assertEquals("C\\u03b2\\ud83d\\udca7", CDX2CDXML.escUnicode("Cβ💧"));
    for (String label : List.of("CH3", "C < O", "A&B", "&]]>x]]>")) {
      String xml = "<s>" + CDX2CDXML.wrapCData(label) + "</s>";
      assertEquals(label, document(xml).getDocumentElement().getTextContent());
    }
  }

  @Test
  void diagnostics() throws Exception {
    var handler = new XmlReader.XmlHandler();
    assertNull(handler.resolveEntity("drawing", null, null, null));
    var err = System.err;
    var bytes = new ByteArrayOutputStream();
    try (var log = new PrintStream(bytes, true, UTF_8)) {
      System.setErr(log);
      var issue = new SAXParseException("drawing", null);
      handler.warning(issue);
      handler.error(issue);
      handler.fatalError(issue);
      new CDXParser().warn("unsupported label");
    } finally {
      System.setErr(err);
    }
    assertEquals(
        List.of(
            "SAX WARNING:drawing", "SAX ERROR:drawing", "SAX FATAL:drawing", "unsupported label"),
        bytes.toString(UTF_8).lines().toList());
  }

  @Test
  void nameFallback() {
    var previous = StructureNameResolver.getInstance();
    var local = new SmilesParser().parseMolecule("CCO");
    var alternate = new SmilesParser().parseMolecule("CC(=O)O");
    var calls = new ArrayList<String>();
    var fake =
        new IStructureNameResolver() {
          public StereoMolecule resolveLocal(String name) {
            calls.add("local " + name);
            return name.equals("ethanol") ? local : null;
          }

          public StereoMolecule resolveRemote(String name) {
            calls.add("fallback " + name);
            return name.equals("acetic acid") ? alternate : null;
          }

          public String[] resolveRemote(String[] names) {
            calls.add("batch " + String.join("/", names));
            String[] codes = new String[names.length];
            for (int i = 0; i < names.length; i++)
              if (names[i].equals("acetic acid")) codes[i] = alternate.getIDCode();
            return codes;
          }
        };
    try {
      StructureNameResolver.setInstance(null);
      assertNull(StructureNameResolver.resolve("ethanol"));
      assertNull(StructureNameResolver.resolveRemote(new String[] {"ethanol"}));
      StructureNameResolver.setInstance(fake);
      assertSame(fake, StructureNameResolver.getInstance());
      assertSame(local, StructureNameResolver.resolve("ethanol"));
      assertSame(alternate, StructureNameResolver.resolve("acetic acid"));
      assertNull(StructureNameResolver.resolve("unknown"));
      assertEquals(
          List.of(
              "local ethanol",
              "local acetic acid",
              "fallback acetic acid",
              "local unknown",
              "fallback unknown"),
          calls);
      String[] names = {"acetic acid", "unknown", "acetic acid"};
      assertArrayEquals(
          new String[] {alternate.getIDCode(), null, alternate.getIDCode()},
          StructureNameResolver.resolveRemote(names));
      assertArrayEquals(new String[] {"acetic acid", "unknown", "acetic acid"}, names);
      assertEquals(6, calls.size());
      assertEquals("batch acetic acid/unknown/acetic acid", calls.get(5));
    } finally {
      StructureNameResolver.setInstance(previous);
    }
  }

  @Test
  void transfer() throws Exception {
    var empty = new StructureTransferData();
    assertEquals(0, empty.getMolecule().getAllAtoms());
    assertNull(empty.getStructureInfo());
    var info = new StructureInfo("methoxide", "M7", "carbon-13", 1.25f, "99%");
    info.setData("source", "generated");
    var mol = new SmilesParser().parseMolecule("[13CH3][O-]");
    var data = new StructureTransferData(mol, info);
    assertSame(mol, data.getMolecule());
    assertSame(info, data.getStructureInfo());
    var buf = new ByteArrayOutputStream();
    try (var out = new ObjectOutputStream(buf)) {
      out.writeObject(data);
    }
    mol.setAtomMass(0, 0);
    info.setData("source", "changed");
    try (var in = new ObjectInputStream(new ByteArrayInputStream(buf.toByteArray()))) {
      var copy = (StructureTransferData) in.readObject();
      var m = copy.getMolecule();
      assertEquals(2, m.getAllAtoms());
      assertEquals(1, m.getAllBonds());
      assertEquals(6, m.getAtomicNo(0));
      assertEquals(13, m.getAtomMass(0));
      assertEquals(8, m.getAtomicNo(1));
      assertEquals(-1, m.getAtomCharge(1));
      var meta = copy.getStructureInfo();
      assertEquals("methoxide", meta.getName());
      assertEquals("M7", meta.getId());
      assertEquals("carbon-13", meta.getComment());
      assertEquals("1.25", meta.getDensity());
      assertEquals("99%", meta.getPurity());
      assertEquals("generated", meta.getData("source"));
    }
    var missing = new StructureInfo("blank", "M8", null, Float.NaN, null);
    assertNull(missing.getDensity());
    assertNull(missing.getPurity());
    assertNull(missing.getComment());
    assertNull(new StructureInfo().getName());
  }
}
