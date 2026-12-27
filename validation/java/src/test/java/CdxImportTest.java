import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.CDXParser;
import java.io.*;
import java.nio.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.parallel.ResourceLock;
import org.junit.jupiter.api.parallel.Resources;

class CdxImportTest {
  private static final boolean PIN = true;

  private static String doc(String content) {
    return "<CDXML><page id='1'><fragment id='2'>" + content + "</fragment></page></CDXML>";
  }

  private static String atom(int id, int z, String p) {
    return "<n id='" + id + "' Element='" + z + "'" + (p == null ? "" : " p='" + p + "'") + "/>";
  }

  private static String bond(int id, int a, int b, String attrs) {
    return "<b id='" + id + "' B='" + a + "' E='" + b + "' " + attrs + "/>";
  }

  private static String pair(String attrs) {
    return doc(atom(3, 6, "10 10") + atom(4, 8, "30 10") + bond(5, 3, 4, attrs));
  }

  private static StereoMolecule read(CDXParser parser, String xml) {
    var m = new StereoMolecule();
    assertTrue(parser.parse(m, xml));
    return m;
  }

  private static StereoMolecule read(String xml) {
    return read(new CDXParser(), xml);
  }

  private static byte[] bytes(String xml) {
    return xml.getBytes(StandardCharsets.UTF_8);
  }

  private static void graph(String smiles, StereoMolecule m) {
    var expected = new SmilesParser().parseMolecule(smiles);
    assertEquals(expected.getAllAtoms(), m.getAllAtoms());
    assertEquals(expected.getAllBonds(), m.getAllBonds());
    assertEquals(expected.getIDCode(), m.getIDCode(), smiles);
  }

  // A hand-built carbon–oxygen pair. CDX positions store y then x, in 16.16 fixed point.
  private static byte[] binary(int order, int style, boolean labelled) {
    return binary(order, style, labelled, 1, false);
  }

  private static byte[] binary(int order, int style, boolean labelled, int charge, boolean legacy) {
    var b = ByteBuffer.allocate(200).order(ByteOrder.LITTLE_ENDIAN);
    b.putLong(0x3030313044436a56L).putInt(0x01020304).putLong(0).putLong(0);
    b.putShort((short) 0x8001).putInt(1).putShort((short) 0x8003).putInt(2);
    for (int id = 3; id <= 4; id++) {
      b.putShort((short) 0x8004).putInt(id);
      b.putInt(0x00020402).putShort((short) (id == 3 ? 6 : 8));
      b.putInt(0x00080200).putInt(10 << 16).putInt((id == 3 ? 10 : 30) << 16);
      if (labelled && id == 3) b.putInt(0x00020420).putShort((short) 13);
      if (labelled && id == 4) {
        if (legacy) b.putInt(0x00040421).putInt(charge << 24);
        else b.putInt(0x00010421).put((byte) charge);
      }
      b.putShort((short) 0);
    }
    b.putShort((short) 0x8005).putInt(5);
    b.putInt(0x00040604).putInt(3).putInt(0x00040605).putInt(4);
    b.putInt(0x00020600).putShort((short) (1 << (order - 1)));
    if (style >= 0) b.putInt(0x00020601).putShort((short) style);
    b.putLong(0);
    return Arrays.copyOf(b.array(), b.position());
  }

  private static String methoxide() {
    return pair("").replace("Element='6'", "Isotope='13'").replace("Element='8'", "Element='8' Charge='-1'");
  }

  @TempDir Path dir;

  @Test
  void inputForms() throws Exception {
    var xml = methoxide().replace("-1", "1");
    graph("[13CH3][OH2+]", read(xml));
    for (var input : List.of(bytes(xml), binary(1, -1, true))) {
      var m = new StereoMolecule();
      assertTrue(new CDXParser().parse(m, input));
      graph("[13CH3][OH2+]", m);
      assertEquals(13, m.getAtomMass(0));
      assertEquals(1, m.getAtomCharge(1));
      var file = dir.resolve(input[0] == '<' ? "test.cdxml" : "test.cdx");
      Files.write(file, input);
      graph("[13CH3][OH2+]", CDXParser.parseFile(file.toString()));
    }
    var parser = new CDXParser();
    var empty = new StereoMolecule();
    assertFalse(parser.parse(empty, (byte[]) null));
    assertFalse(parser.parse(empty, new byte[0]));
    assertEquals(0, empty.getAllAtoms());
  }

  @Test
  void signedCharge() {
    for (boolean legacy : new boolean[] {false, true}) {
      for (int q : new int[] {-1, 0, 1}) {
        var m = new StereoMolecule();
        assertTrue(new CDXParser().parse(m, binary(1, -1, true, q, legacy)));
        assertEquals(PIN ? (legacy ? q << 24 : q & 255) : q, m.getAtomCharge(1));
        assertEquals(13, m.getAtomMass(0));
        if (!PIN) graph(q == 0 ? "[13CH3]O" : q == 1 ? "[13CH3][OH2+]" : "[13CH3][O-]", m);
      }
    }
  }

  @Test
  void separateInputs() {
    var parser = new CDXParser();
    for (String xml : List.of(pair("Order='2'"), methoxide(), pair("Order='2'"))) {
      var m = new StereoMolecule();
      assertTrue(parser.parse(m, bytes(xml)));
      graph(xml.contains("Isotope") ? "[13CH3][O-]" : "C=O", m);
    }
    var destination = read(pair("Order='2'"));
    assertTrue(new CDXParser().parse(destination, methoxide()));
    graph("C=O.[13CH3][O-]", destination);
  }

  @Test
  void reuse() {
    for (int offset : new int[] {0, 100}) {
      var p = new CDXParser();
      var first = read(p, pair("Order='2'"));
      var second = read(p, methoxide().replace("'3'", "'" + (3 + offset) + "'")
          .replace("'4'", "'" + (4 + offset) + "'").replace("'5'", "'" + (5 + offset) + "'"));
      graph("C=O", first);
      graph(PIN ? "C=O.[13CH3][O-]" : "[13CH3][O-]", second);
    }
  }

  @Test
  void coordinates() {
    for (String xml : List.of(pair(""), pair("").replace("10 10", "-70 -100").replace("30 10", "-50 -100"),
        pair("").replace("10 10", "20 20").replace("30 10", "60 20"))) {
      var m = read(xml);
      assertEquals(-0.725, m.getAtomX(0), 1e-12);
      assertEquals(0.725, m.getAtomX(1), 1e-12);
      assertEquals(0, m.getAtomY(0), 1e-12);
      assertEquals(0, m.getAtomY(1), 1e-12);
    }
    var s = pair("").replace("30 10", "10 10");
    assertEquals(0, read(s).getAverageBondLength());
    var p = new CDXParser();
    p.setCleanCoordinates();
    var m = read(p, s);
    graph("CO", m);
    assertTrue(m.getAtomCoordinates(0).distance(m.getAtomCoordinates(1)) > 0.5);
  }

  @Test
  void cleanBytes() {
    var input = binary(1, -1, false);
    // Locate the second position and set its x equal to that of the first.
    var b = ByteBuffer.wrap(input).order(ByteOrder.LITTLE_ENDIAN);
    int changed = 0;
    for (int i = 0; i <= input.length - 12; i++)
      if (b.getInt(i) == 0x00080200 && b.getInt(i + 8) == 30 << 16) {
        b.putInt(i + 8, 10 << 16);
        changed++;
      }
    assertEquals(1, changed);
    var p = new CDXParser();
    p.setCleanCoordinates();
    for (byte[] data : List.of(input, bytes(pair("").replace("30 10", "10 10")))) {
      var m = new StereoMolecule();
      assertTrue(p.parse(m, data));
      // Computing an IDCode first may invent coordinates and mask a missing cleanup.
      assertEquals(!PIN, m.getAtomCoordinates(0).distance(m.getAtomCoordinates(1)) > 0.5);
      graph("CO", m);
    }
  }

  @Test
  void spacedPosition() {
    for (String pos : List.of("10  10", " 10 10 ", "10&#x9; 10")) {
      var m = read(pair("").replace("10 10", pos));
      assertEquals(!PIN, Double.isFinite(m.getAtomX(0)) && Double.isFinite(m.getAtomY(0)));
      if (!PIN) {
        assertEquals(-0.725, m.getAtomX(0), 1e-12);
        assertEquals(0, m.getAtomY(0), 1e-12);
      }
    }
  }

  @Test
  @ResourceLock(Resources.SYSTEM_ERR)
  void omittedPosition() {
    var err = System.err;
    var log = new ByteArrayOutputStream();
    try (var capture = new PrintStream(log)) {
      System.setErr(capture);
      for (int mask = 0; mask < 7; mask++) {
        String xml = doc(atom(3, 6, (mask & 1) == 0 ? null : "10 10")
            + atom(4, 6, (mask & 2) == 0 ? null : "30 10") + atom(5, 8, (mask & 4) == 0 ? null : "50 20")
            + bond(6, 3, 4, "") + bond(7, 4, 5, ""));
        var m = new StereoMolecule();
        assertEquals(!PIN, new CDXParser().parse(m, xml));
        if (PIN) assertEquals(0, m.getAllAtoms());
        else {
          for (int i = 0; i < 3; i++) {
            assertFalse(m.isMarkedAtom(i));
            if (i > 0) assertTrue(m.getAtomCoordinates(i - 1).distance(m.getAtomCoordinates(i)) > 0.5);
          }
          if (mask == 3) {
            assertTrue(m.getAtomX(0) < m.getAtomX(1));
            assertEquals(m.getAtomY(0), m.getAtomY(1), 1e-12);
          }
          graph("CCO", m);
          var destination = new StereoMolecule();
          destination.addAtom(12.75, 5.5);
          destination.setAtomicNo(0, 11);
          destination.setAtomCharge(0, 1);
          destination.setAtomMarker(0, true);
          assertTrue(new CDXParser().parse(destination, xml));
          assertTrue(destination.isMarkedAtom(0));
          assertEquals(12.75, destination.getAtomX(0));
          assertEquals(5.5, destination.getAtomY(0));
          graph("[Na+].CCO", destination);
        }
      }
      if (!PIN) {
        String alkene = atom(3, 9, null) + atom(4, 6, null) + atom(5, 6, null) + atom(6, 17, null)
            + bond(7, 3, 4, "") + bond(8, 4, 5, "Order='2'") + bond(9, 5, 6, "");
        graph("FC=CCl", read(doc(alkene)));
      }
    } finally {
      System.setErr(err);
    }
    assertEquals(PIN, log.toString().contains("NullPointerException"));
  }

  @Test
  void ordinaryBonds() {
    graph("CO", read(pair("")));
    graph("C=O", read(pair("Order='2'")));
    graph("CO", read(pair("Display='Bold'")));
    var m = read(pair("Order='1.5'"));
    assertEquals(Molecule.cBondTypeDelocalized, m.getBondType(0));
  }

  @Test
  void styles() {
    for (int style : new int[] {0, 1, 5}) {
      String name = style == 0 ? "Solid" : style == 1 ? "Dash" : "Bold";
      for (int order : new int[] {1, 2}) {
        String xml = pair("Order='" + order + "' Display='" + name + "'");
        var text = read(xml);
        var raw = new StereoMolecule();
        boolean present = !PIN || style == 5;
        assertEquals(present, new CDXParser().parse(raw, binary(order, style, false)));
        for (var m : List.of(text, raw)) {
          assertEquals(present ? 1 : 0, m.getAllBonds());
          if (present) assertEquals(PIN ? 1 : order, m.getBondOrder(0));
        }
      }
    }
    String nitrile = pair("Order='3' Display='Solid'").replace("Element='8'", "Element='7'");
    var m = read(nitrile);
    if (PIN) assertEquals(0, m.getAllBonds());
    else graph("C#N", m);
  }

  private static String stereo(String display) {
    boolean reverse = display.endsWith("End");
    return doc(atom(3, 6, "30 30") + atom(4, 9, "30 10") + atom(5, 17, "10 40")
        + atom(6, 35, "50 40") + bond(7, reverse ? 4 : 3, reverse ? 3 : 4, "Display='" + display + "'")
        + bond(8, 3, 5, "") + bond(9, 3, 6, ""));
  }

  @Test
  void wedgeEnds() {
    for (String end : List.of("Begin", "End")) {
      var up = read(stereo("Wedge" + end));
      var down = read(stereo("WedgedHash" + end));
      graph("F[C@H](Cl)Br", up);
      graph("F[C@@H](Cl)Br", down);
      assertEquals(Molecule.cBondTypeUp, up.getBondType(0));
      assertEquals(Molecule.cBondTypeDown, down.getBondType(0));
      assertEquals(0, up.getBondAtom(0, 0));
      assertEquals(0, down.getBondAtom(0, 0));
      assertNotEquals(up.getIDCode(), down.getIDCode());
    }
  }

  @Test
  void hollow() {
    for (String end : List.of("Begin", "End")) {
      var m = read(stereo("HollowWedge" + end));
      graph(PIN ? "ClCBr" : "F[C@H](Cl)Br", m);
      if (!PIN) assertEquals(Molecule.cBondTypeUp, m.getBondType(0));
    }
  }

  @Test
  void wavy() {
    for (int order : new int[] {1, 2}) {
      var m = read(pair("Display='Wavy' Order='" + order + "'"));
      var b = new StereoMolecule();
      assertTrue(new CDXParser().parse(b, binary(order, 8, false)));
      for (var x : List.of(m, b)) {
        assertEquals(PIN ? -1 : order == 1 ? Molecule.cBondTypeSingle : Molecule.cBondTypeCross,
            x.getBondType(0));
        assertEquals(PIN ? 0 : order, x.getBondOrder(0));
      }
    }
    var adjacent = read(doc(atom(3, 6, "10 10") + atom(4, 6, "30 10") + atom(5, 8, "50 10")
        + bond(6, 3, 4, "Display='Wavy'") + bond(7, 4, 5, "Order='2'")));
    assertEquals(PIN ? 1 : 2, adjacent.getBondOrder(1));
    for (String d : List.of("WavyWedgeBegin", "WavyWedgeEnd"))
      graph(PIN ? "ClCBr" : "FC(Cl)Br", read(stereo(d)));
  }

  @Test
  void salts() {
    graph("[Na+].[Cl-]", read(doc("<n id='3' p='10 10' Element='11' Charge='1'/>"
        + "<n id='4' p='30 10' Element='17' Charge='-1'/>")));
    // A stray unlabeled carbon is deliberately ignored.
    assertEquals(0, read(doc("<n id='3' p='10 10'/>")).getAllAtoms());
  }

  @Test
  void lightIons() {
    for (int z : new int[] {8, 9}) {
      var m = read(doc("<n id='3' p='10 10' Element='11' Charge='1'/>"
          + "<n id='4' p='30 10' Element='" + z + "' Charge='-1'/>"));
      graph(PIN ? "[Na+]" : z == 8 ? "[Na+].[OH-]" : "[Na+].[F-]", m);
      assertEquals(PIN ? 1 : 0, m.getAtomCharge(0) + (m.getAllAtoms() == 2 ? m.getAtomCharge(1) : 0));
    }
  }

  @Test
  @ResourceLock(Resources.LOCALE)
  void isotopeLocale() {
    var old = Locale.getDefault();
    var format = Locale.getDefault(Locale.Category.FORMAT);
    var display = Locale.getDefault(Locale.Category.DISPLAY);
    try {
      for (String language : List.of("en", "tr", "az")) {
        Locale.setDefault(Locale.forLanguageTag(language));
        var xml = read(methoxide().replace("-1", "1"));
        var raw = new StereoMolecule();
        assertTrue(new CDXParser().parse(raw, binary(1, -1, true)));
        for (var m : List.of(xml, raw)) {
          assertEquals(PIN && !language.equals("en") ? 0 : 13, m.getAtomMass(0));
          assertEquals(1, m.getAtomCharge(1));
        }
      }
    } finally {
      Locale.setDefault(old);
      Locale.setDefault(Locale.Category.FORMAT, format);
      Locale.setDefault(Locale.Category.DISPLAY, display);
    }
  }

  @Test
  void nickname() {
    String node = "<n id='4' p='30 10' NodeType='Nickname'><t id='12'><s>OMe</s></t>"
        + "<fragment id='5'><n id='6' p='10 10' NodeType='ExternalConnectionPoint'/>"
        + atom(7, 8, "30 10") + atom(8, 6, "50 10") + bond(9, 6, 7, "") + bond(10, 7, 8, "")
        + "</fragment></n>";
    graph("COC", read(doc(atom(3, 6, "10 10") + node + bond(11, 3, 4, ""))));
  }

  @Test
  void repeatUnit() {
    String chain = atom(3, 9, "10 10") + atom(4, 6, "30 10").replace("Element", "Isotope='13' Element")
        + atom(5, 8, "50 10") + atom(6, 17, "70 10") + bond(7, 3, 4, "") + bond(8, 4, 5, "") + bond(9, 5, 6, "");
    for (int n : new int[] {1, 2, 3, 4}) {
      String group = "<bracketedgroup id='10' BracketUsage='MultipleGroup' BracketedObjectIDs='4 5' RepeatCount='"
          + n + "'><crossingbond id='11' BondID='7' InnerAtomID='4'/>"
          + "<crossingbond id='12' BondID='9' InnerAtomID='5'/></bracketedgroup>";
      graph("F" + "[13CH2]O".repeat(n) + "Cl", read(doc(chain + group)));
    }
  }
}
