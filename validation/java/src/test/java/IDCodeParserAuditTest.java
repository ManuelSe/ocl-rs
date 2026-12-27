import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.Isolated;

@Isolated // printContent writes directly to stdout.
class IDCodeParserAuditTest {
  private static final boolean PIN = true;
  // Hand-packed bit fields for ethane in both formats. See docs/idcode-parser.md.
  private static final String V2 = "RF@Qb@", V3 = "eF@Hp@", XY = "!B_?x";
  private static final String HF = "fHd`@@";

  private static byte[] bytes(String s) {
    return s.getBytes(StandardCharsets.US_ASCII);
  }

  private static void pair(StereoMolecule m) {
    assertEquals(2, m.getAllAtoms());
    assertEquals(1, m.getAllBonds());
    assertEquals(6, m.getAtomicNo(0));
    assertEquals(6, m.getAtomicNo(1));
    assertEquals(0, m.getBondAtom(0, 0));
    assertEquals(1, m.getBondAtom(1, 0));
    assertEquals(1, m.getBondOrder(0));
  }

  private static void point(StereoMolecule m, double x, double y, double z) {
    assertEquals(x, m.getAtomX(1), 1e-12);
    assertEquals(y, m.getAtomY(1), 1e-12);
    assertEquals(z, m.getAtomZ(1), 1e-12);
  }

  private static void ethane(StereoMolecule m, double x) {
    pair(m);
    point(m, x, 0, 0);
  }

  private static String dump(IDCodeParserWithoutCoordinateInvention p, String id, String coords) {
    var log = new ByteArrayOutputStream();
    var original = System.out;
    try (var capture = new PrintStream(log)) {
      System.setOut(capture);
      p.printContent(bytes(id), coords == null ? null : bytes(coords));
    } finally {
      System.setOut(original);
    }
    return log.toString();
  }

  @Test
  void diagnostic() {
    var p = new IDCodeParserWithoutCoordinateInvention();
    var planar = dump(p, V3, XY);
    var vertical = dump(p, V3, "!b?oy?");
    var horizontal = dump(p, V3, "!b_?{~");
    var hydrogen = dump(p, HF, "#b?oy?");
    var absolute = dump(p, V3, "!r?oy?@@@@@@");
    assertTrue(planar.contains(PIN ? "Raw coords:1 (126,-1)" : "Raw coords:1 (127,0)"));
    for (String z : List.of(vertical, absolute))
      assertTrue(z.contains(PIN ? "Raw coords:1 (-1,-1,-1)" : "Raw coords:1 (0,0,127)"));
    assertTrue(horizontal.contains(PIN ? "Raw coords:1 (126,-1,126)" : "Raw coords:1 (127,0,0)"));
    assertTrue(
        hydrogen.contains(
            "hydrogen coords (1 expected): 0 " + (PIN ? "(-1,-1,126)" : "(0,0,127)")));
    assertTrue(absolute.contains("targetAVBL:0.1"));
    if (!PIN) {
      assertTrue(planar.contains("1 (1.5,0)"));
      assertTrue(horizontal.contains("1 (1.5,0,0)"));
      assertTrue(vertical.contains("1 (0,0,1.5)"));
    }
    point(p.getCompactMolecule(V3, "!b?oy?"), 0, 0, 1.5);
  }

  @Test
  void versions() {
    var p = new IDCodeParserWithoutCoordinateInvention();
    for (String id : List.of(V2, V3)) {
      int version = id.equals(V2) ? 8 : 9;
      assertEquals(version, p.getIDCodeVersion(id));
      assertEquals(version, p.getIDCodeVersion(bytes(id)));
      assertEquals(2, p.getAtomCount(id));
      assertEquals(2, p.getAtomCount(bytes(id), 0));
      assertArrayEquals(new int[] {2, 1}, p.getAtomAndBondCounts(id, null));
      int[] out = {-1, -1};
      assertSame(out, p.getAtomAndBondCounts(bytes(id), 0, out));
      assertArrayEquals(new int[] {2, 1}, out);
      var m = p.getCompactMolecule(id);
      ethane(m, 0);
      assertNull(m.getIDCode()); // Documented when coordinates are absent but parities valid.
      String text = dump(p, id, null);
      assertTrue(text.contains("version:" + version));
      assertTrue(text.contains("allAtoms:2 allBonds:1"));
      assertTrue(text.contains("bonds: 0-1"));
      p.parse(m, id, XY);
      assertEquals(V3, m.getIDCode());
    }
    for (String id : List.of("d@", "dH")) {
      var m = p.getCompactMolecule(bytes(id));
      assertEquals(id.equals("dH"), m.isFragment());
      assertEquals(0, m.getAllAtoms());
      assertEquals(id, m.getIDCode());
      assertEquals(0, p.getAtomCount(id));
      assertArrayEquals(new int[] {0, 0}, p.getAtomAndBondCounts(id, new int[] {-1, -1}));
    }
  }

  @Test
  void stereoVersions() {
    // Central carbon followed by F, Cl, Br and I in this order. No coordinates.
    String common = "JPBIHJHvHZrOjh";
    String[] old = {"J@", "F@", "N@"};
    String[] current = {"H@", "D@", "C`@", "K`@", "G`@", "O`@"};
    var p = new IDCodeParserWithoutCoordinateInvention();
    for (boolean legacy : new boolean[] {true, false}) {
      var tails = legacy ? old : current;
      for (int i = 0; i < tails.length; i++) {
        String id = (legacy ? "s" : "g") + common + tails[i];
        assertEquals(legacy ? 8 : 9, p.getIDCodeVersion(id));
        assertArrayEquals(new int[] {5, 4}, p.getAtomAndBondCounts(id, null));
        var m = p.getCompactMolecule(id);
        m.ensureHelperArrays(Molecule.cHelperParities);
        int[] elements = {6, 9, 17, 35, 53};
        for (int j = 0; j < elements.length; j++) {
          assertEquals(elements[j], m.getAtomicNo(j));
          if (j != 0) assertEquals(1, m.getBondOrder(m.getBond(0, j)));
        }
        assertEquals(
            i % 2 == 0 ? Molecule.cAtomParity1 : Molecule.cAtomParity2, m.getAtomParity(0));
        assertEquals(
            i < 2 ? Molecule.cESRTypeAbs : i < 4 ? Molecule.cESRTypeAnd : Molecule.cESRTypeOr,
            m.getAtomESRType(0));
        assertEquals(i < 2 ? -1 : legacy ? 0 : 3, m.getAtomESRGroup(0));
      }
    }
  }

  @Test
  void missingRecords() {
    var p = new IDCodeParserWithoutCoordinateInvention();
    for (String id : new String[] {null, ""}) {
      byte[] raw = id == null ? null : bytes(id);
      assertNull(p.getCompactMolecule(id));
      assertNull(p.getCompactMolecule(raw));
      assertEquals(-1, p.getIDCodeVersion(id));
      assertEquals(0, p.getAtomCount(id));
      assertEquals(0, p.getAtomCount(raw, 0));
      assertNull(p.getAtomAndBondCounts(id, null));
      assertNull(p.getAtomAndBondCounts(raw, 0, null));
      assertFalse(p.coordinatesAreAbsolute(id));
      assertFalse(p.coordinatesAre3D(V3, id));
      var m = p.getCompactMolecule(V3);
      p.parse(m, id);
      assertEquals(0, m.getAllAtoms());
      p.parse(m, V3);
      p.parse(m, raw);
      assertEquals(0, m.getAllAtoms());
    }
    assertNull(p.getCompactMolecule((String) null, XY));
    assertNull(p.getCompactMolecule((byte[]) null, bytes(XY)));
    var m = p.getCompactMolecule(V3, XY);
    p.parse(m, bytes(V3), V3.length());
    assertEquals(0, m.getAllAtoms());
    assertEquals(0, p.getAtomCount(bytes(V3), V3.length()));
    p.parse(m, bytes(V3), bytes(XY), 0, XY.length());
    ethane(m, 0);
  }

  @Test
  void countOffsets() {
    var p = new IDCodeParserWithoutCoordinateInvention();
    for (String prefix : List.of("fH@@ ", "d@ ", "fH@@ fH@@ ", "dH\tRF@Qb@ ")) {
      int[] first = prefix.startsWith("f") ? new int[] {1, 0} : new int[] {0, 0};
      for (String id : List.of(V2, V3)) {
        int start = prefix.length();
        var record = bytes(prefix + id + " fH@@");
        p.neglectSpaceDelimitedCoordinates();
        assertEquals(2, p.getAtomCount(record, start));
        pair(p.getCompactMolecule(record, start));
        var m = new StereoMolecule();
        p.parse(m, record, start);
        pair(m);
        for (int[] output : new int[][] {null, {-5, -2}}) {
          int[] counts = p.getAtomAndBondCounts(record, start, output);
          if (output != null) assertSame(output, counts);
          assertArrayEquals(PIN ? first : new int[] {2, 1}, counts);
        }
      }
    }
    var payload = bytes(V3 + " dH");
    assertArrayEquals(
        PIN ? new int[] {2, 1} : new int[] {0, 0},
        p.getAtomAndBondCounts(payload, V3.length() + 1, null));
    if (!PIN) assertNull(p.getAtomAndBondCounts(payload, payload.length, null));
  }

  @Test
  void widthChanges() {
    var p = new IDCodeParserWithoutCoordinateInvention();
    for (int n : new int[] {1, 2, 3, 4, 7, 8, 15, 16, 31, 32, 63, 64, 127, 128, 255, 256}) {
      var m = new StereoMolecule();
      for (int i = 0; i < n; i++) {
        m.addAtom(6);
        if (i > 0) m.addBond(i - 1, i, Molecule.cBondTypeSingle);
      }
      for (int closure = 0; closure <= (n >= 3 ? 1 : 0); closure++) {
        if (closure == 1) m.addBond(n - 1, 0, Molecule.cBondTypeSingle);
        String id = new Canonizer(m).getIDCode();
        assertEquals(9, p.getIDCodeVersion(id));
        assertEquals(n, p.getAtomCount(bytes(V2 + " " + id), V2.length() + 1));
        assertArrayEquals(new int[] {n, n - 1 + closure}, p.getAtomAndBondCounts(id, null));
        var parsed = p.getCompactMolecule(id);
        assertEquals(n, parsed.getAllAtoms());
        assertEquals(n - 1 + closure, parsed.getAllBonds());
      }
    }
  }

  @Test
  void currentCoordinates() throws Exception {
    var p = new IDCodeParserWithoutCoordinateInvention();
    for (String data :
        List.of("!B_?x", "!R_?x@@@@", "!b?oy?", "!r?oy?@@@@@@", "#b?oy?", "#r?oy?@@@@@@")) {
      boolean hydrogen = data.startsWith("#");
      boolean spatial = Character.isLowerCase(data.charAt(1));
      boolean absolute = data.endsWith("@");
      double length = absolute ? 0.1 : 1.5;
      String id = hydrogen ? HF : V3;
      byte[] ids = bytes("d@ " + id);
      byte[] fields = bytes("!B_?x " + data);
      assertEquals(spatial, p.coordinatesAre3D(id, data));
      assertEquals(spatial, p.coordinatesAre3D(bytes(id), bytes(data)));
      assertEquals(spatial, p.coordinatesAre3D(ids, fields, 3, 6));
      assertEquals(absolute, p.coordinatesAreAbsolute(data));
      assertEquals(absolute, p.coordinatesAreAbsolute(bytes(data)));
      assertEquals(absolute, p.coordinatesAreAbsolute(fields, 6));
      var m = p.getCompactMolecule(ids, fields, 3, 6);
      assertEquals(2, m.getAllAtoms());
      assertEquals(1, m.getAllBonds());
      assertEquals(hydrogen ? 9 : 6, m.getAtomicNo(0));
      assertEquals(hydrogen ? 1 : 6, m.getAtomicNo(1));
      assertEquals(hydrogen ? 1 : 2, p.getAtomCount(id));
      point(m, spatial ? 0 : length, 0, spatial ? length : 0);
      // The coordinate-only path must leave the graph alone. Its known
      // numerical defect is independently isolated in CoordinateDecodeAuditTest.
      var xyz = new Coordinates[] {new Coordinates(), new Coordinates()};
      p.parseCoordinates(fields, 6, m, xyz);
      assertTrue(Double.isFinite(xyz[1].distance(xyz[0])));
      point(m, spatial ? 0 : length, 0, spatial ? length : 0);
      p.parse(m, ids, fields, 3, 6);
      point(m, spatial ? 0 : length, 0, spatial ? length : 0);
    }
  }

  @Test
  void neglectSpace() {
    String inline = V3 + " " + XY;
    for (var p : List.of(new IDCodeParserWithoutCoordinateInvention(), new IDCodeParser(false))) {
      var m = new StereoMolecule();
      for (boolean ignore : new boolean[] {false, true, true}) {
        if (ignore) p.neglectSpaceDelimitedCoordinates();
        double want = ignore ? 0 : 1.5;
        double early = PIN ? 1.5 : want;
        p.parse(m, inline);
        ethane(m, early);
        p.parse(m, bytes(inline));
        ethane(m, want);
        ethane(p.getCompactMolecule(inline), early);
        ethane(p.getCompactMolecule(bytes(inline)), early);
        ethane(p.getCompactMolecule(bytes("d@ " + inline), 3), want);
        p.parse(m, bytes("d@ " + inline), 3);
        ethane(m, want);
        p.parse(m, V3, XY);
        ethane(m, 1.5);
        p.parse(m, bytes(V3), bytes(XY));
        ethane(m, 1.5);
        ethane(p.getCompactMolecule(V3, XY), 1.5);
        ethane(p.getCompactMolecule(bytes(V3), bytes(XY)), 1.5);
      }
    }
  }

  @Test
  void legacyOffsets() {
    var p = new IDCodeParserWithoutCoordinateInvention();
    for (String data : List.of("xS", "SSx", "xS'((((((", "SSx'((((((((")) {
      boolean absolute = data.contains("'");
      boolean spatial = data.startsWith("SS");
      double x = spatial ? (absolute ? 0.1 : 0) : (absolute ? 0.2 : 37);
      double y = absolute ? 0.1 : 0;
      double z = spatial ? (absolute ? 0.2 : 1.5) : 0;
      var ids = bytes("fH@@ " + V3);
      var coords = bytes("ABCD" + data);
      assertEquals(spatial, p.coordinatesAre3D(ids, coords, 5, 4));
      assertEquals(absolute, p.coordinatesAreAbsolute(coords, 4));
      var m = p.getCompactMolecule(V3, data);
      point(m, x, y, z);
      p.parse(m, V3 + " " + data);
      point(m, x, y, z);
      p.parse(m, ids, coords, 5, 4);
      point(m, PIN ? -18 : x, PIN ? -17 : y, PIN ? 0 : z);
      m = p.getCompactMolecule(ids, coords, 5, 4);
      point(m, PIN ? -18 : x, PIN ? -17 : y, PIN ? 0 : z);
      m = p.getCompactMolecule(V3 + " " + data);
      point(m, PIN ? 18 : x, PIN ? -13 : y, PIN ? 0 : z);
      var raw = new StereoMolecule();
      p.parse(raw, bytes(V3 + " " + data));
      point(raw, PIN ? 0 : x, PIN ? 0.5 : y, PIN ? 0 : z);
      if (!PIN) {
        p.parse(m, bytes("fH@@ " + V3 + " " + data), 5);
        point(m, x, y, z);
        p.parse(m, ids, bytes("xS " + data + " SSx"), 5, 3);
        point(m, x, y, z);
      }
    }
    var record = bytes("xS SSx'((((((((");
    assertEquals(PIN, p.coordinatesAre3D(bytes(V3), record));
    assertEquals(PIN, p.coordinatesAreAbsolute(record));
    p.neglectSpaceDelimitedCoordinates();
    var reused = new StereoMolecule();
    p.parse(reused, bytes(V3 + " SSx"));
    ethane(reused, 0);
    var m = p.getCompactMolecule(bytes(V3 + " SSx"), 0);
    ethane(m, 0);
  }

  @Test
  void mappings() {
    var p = new IDCodeParserWithoutCoordinateInvention();
    for (String data : List.of("JsP", "IsP", "Ksh")) {
      var m = p.getCompactMolecule(V3);
      for (boolean prefixed : new boolean[] {false, true}) {
        if (prefixed) p.parseMapping(bytes("IsP " + data), 4);
        else p.parseMapping(bytes(data));
        assertEquals(3, m.getAtomMapNo(0));
        assertEquals(11, m.getAtomMapNo(1));
        assertEquals(!data.equals("IsP"), m.isAutoMappedAtom(0));
        assertEquals(data.equals("JsP"), m.isAutoMappedAtom(1));
        p.parseMapping(null);
        p.parseMapping(bytes(" "));
        p.parseMapping(bytes(data), data.length());
        assertEquals(3, m.getAtomMapNo(0));
        assertEquals(11, m.getAtomMapNo(1));
        m = p.getCompactMolecule(V2);
        assertEquals(0, m.getAtomMapNo(0));
        assertEquals(0, m.getAtomMapNo(1));
      }
    }
  }
}
