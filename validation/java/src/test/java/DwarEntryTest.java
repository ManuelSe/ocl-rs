import static com.actelion.research.chem.io.DWARFileParser.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.*;
import com.actelion.research.chem.reaction.*;
import com.actelion.research.util.BinaryEncoder;
import java.io.*;
import java.lang.management.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class DwarEntryTest {
  private static final boolean PIN = true;
  private static final String START = "<datawarrior-fileinfo>\n<version=\"3.3\">\n";
  private static final String END = "</datawarrior-fileinfo>\n";
  private static final String FIRST = "<datawarrior properties>";
  private static final String LAST = "</datawarrior properties>";
  private static final String TEMPLATE = FIRST + "\n<foo=\"bar\">\n" + LAST + "\n";
  private static final int BUFFER = MODE_BUFFER_HEAD_AND_TAIL;
  @TempDir Path dir;

  private static DWARFileParser parser(String s, int mode) {
    var p = new DWARFileParser(new StringReader(s), mode);
    assertTrue(p.isOpen());
    return p;
  }

  private static DWARFileCreator writer(StringWriter w) {
    return new DWARFileCreator(new BufferedWriter(w));
  }

  private static String output(StringWriter w) {
    return w.toString().replace("\r\n", "\n");
  }

  private static String head(int n) {
    return START + (n < 0 ? "" : "<rowcount=\"" + n + "\">\n") + END;
  }

  private static StereoMolecule mol(String s) {
    return new SmilesParser().parseMolecule(s);
  }

  private static void carbonyl(StereoMolecule m) {
    assertEquals(2, m.getAtoms());
    assertEquals(1, m.getBonds());
    assertEquals(2, m.getBondOrder(0));
    assertEquals(Set.of(6, 8), Set.of(m.getAtomicNo(0), m.getAtomicNo(1)));
  }

  @Test
  void noCoordinates() throws Exception {
    var w = new StringWriter();
    var c = writer(w);
    int k = c.addStructureColumn("Molecule", null);
    c.writeHeader(1);
    if (PIN)
      assertThrows(
          ArrayIndexOutOfBoundsException.class, () -> c.setRowStructure(mol("C=O"), k, -1));
    else c.setRowStructure(mol("C=O"), k, -1);
    c.writeCurrentRow();
    c.writeEnd();
    var p = parser(output(w), 1);
    assertTrue(p.next());
    assertNull(p.getCoordinates());
    carbonyl(p.getMolecule());
    assertFalse(p.next());
  }

  @Test
  void structureRoundTrip() throws Exception {
    var w = new StringWriter();
    var c = writer(w);
    int structure = c.addStructureColumn("Structure", "Name");
    int xy = c.add2DCoordinatesColumn(structure);
    int name = c.addAlphanumericalColumn("Name");
    int fp = c.addDescriptorColumn("FragFp", "old", structure);
    c.writeHeader(2);
    var m = mol("C=O");
    c.setRowStructure(m, structure, xy);
    c.setRowValue("CO sample", name);
    c.setRowValue("old-version", fp);
    c.writeCurrentRow();
    c.writeCurrentRow();
    c.writeEnd();
    var p = parser(output(w), 1);
    assertTrue(p.hasStructures());
    assertTrue(p.hasStructureCoordinates());
    assertArrayEquals(new String[] {"Name"}, p.getFieldNames());
    assertEquals(0, p.getFieldIndex("Name"));
    assertEquals(-1, p.getFieldIndex("Structure"));
    assertEquals(0, p.getSpecialFieldIndex("Structure"));
    assertEquals(-1, p.getSpecialFieldIndex("none"));
    assertEquals(1, p.getChildFieldIndex("Structure", "idcoordinates2D"));
    assertEquals(-1, p.getChildFieldIndex("Other", "idcoordinates2D"));
    assertEquals("old", p.getSpecialFieldMap().get("FragFp").version);
    assertTrue(p.next());
    assertEquals("old-version", p.getSpecialFieldData(fp));
    assertNull(p.getIndex());
    assertEquals("CO sample", p.getMoleculeName());
    assertEquals("CO sample", p.getMolecule().getName());
    assertNotNull(p.getCoordinates());
    carbonyl(p.getMolecule());
    assertEquals(m.getIDCode(), p.getIDCode());
    assertTrue(p.next());
    assertNull(p.getIDCode());
    assertNull(p.getCoordinates());
    assertNull(p.getMoleculeName());
    assertNull(p.getMolecule());
    assertEquals("", p.getFieldData(0));
    assertFalse(p.next());
  }

  @Test
  void plainProperties() {
    var c = writer(new StringWriter());
    c.addAlphanumericalColumn("Text");
    assertNull(c.getColumnProperties("Missing"));
    if (PIN) assertThrows(NullPointerException.class, () -> c.getColumnProperties("Text"));
    else assertNull(c.getColumnProperties("Text"));
    c.addColumnProperty(0, "description", "α");
    assertEquals("α", c.getColumnProperties("Text").getProperty("description"));
  }

  @Test
  void fields() throws Exception {
    var w = new StringWriter();
    var c = writer(w);
    for (String title : new String[] {null, " ", "Name", " name ", "A\tB", "T 7", "T 7"})
      c.addAlphanumericalColumn(title);
    String[] titles = {"Column 1", "Column 2", "Name", "name 2", "A_B", "T 7", "T 8"};
    assertArrayEquals(titles, c.getColumnTitles());
    c.getColumnTitles()[0] = "modified";
    assertArrayEquals(titles, c.getColumnTitles());
    c.addColumnProperty(2, "description", "Ångström");
    c.addColumnProperty(2, "empty", "");
    assertNull(c.getColumnProperties("Column 1"));
    c.writeHeader(-1);
    c.setRowValue("α\r\nβ\rγ\nx\ty", 2);
    c.writeCurrentRow();
    c.writeCurrentRow();
    c.writeEnd();
    var p = parser(output(w), 1);
    assertEquals(-1, p.getRowCount());
    assertArrayEquals(titles, p.getFieldNames());
    assertNull(p.getHeadOrTail());
    assertNull(p.getDetails());
    assertFalse(p.hasStructures());
    assertEquals("Ångström", p.getColumnProperties("Name").getProperty("description"));
    assertEquals("", p.getColumnProperties("Name").getProperty("empty"));
    assertTrue(p.next());
    assertEquals("\t\tα<NL>β<NL>γ<NL>x<TAB>y\t\t\t\t", p.getRow());
    assertEquals("α\nβ\nγ\nx\ty", p.getFieldData(2));
    assertNull(p.getReaction(true));
    assertTrue(p.next());
    for (int i = 0; i < titles.length; i++) assertEquals("", p.getFieldData(i));
    assertFalse(p.next());
  }

  @Test
  void templateEnd() throws Exception {
    var w = new StringWriter();
    var c = writer(w);
    c.addAlphanumericalColumn("A");
    c.writeHeader(1);
    c.setRowValue("test", 0);
    c.writeCurrentRow();
    c.writeTemplate(new ArrayList<>(List.of("<foo=\"bar\">")));
    c.writeEnd();
    assertEquals(
        head(1) + "A\ntest\n" + (PIN ? TEMPLATE.replace(LAST, FIRST) : TEMPLATE), output(w));
  }

  @Test
  void emptyTemplate() throws Exception {
    var w = new StringWriter();
    var c = writer(w);
    c.addAlphanumericalColumn("Name");
    c.writeHeader(-1);
    c.writeTemplate(null);
    c.writeTemplate(new ArrayList<>());
    c.writeEnd();
    assertEquals(head(-1) + "Name\n", output(w));
  }

  @Test
  void noTail() throws Exception {
    for (String rows : List.of("", "one\ntwo\n")) {
      var master = parser(head(-1) + "Name\n" + rows, BUFFER);
      var w = new StringWriter();
      var c = writer(w);
      c.setMasterCopy(master);
      c.writeHeader(-1);
      c.setRowValue("new", 0);
      c.writeCurrentRow();
      if (PIN) assertThrows(NullPointerException.class, c::writeEnd);
      else {
        c.writeEnd();
        assertEquals(head(-1) + "Name\nnew\n", output(w));
      }
      assertEquals(PIN ? Collections.singletonList(null) : List.of(), master.getHeadOrTail());
    }
  }

  @Test
  void masterCopy() throws Exception {
    String header =
        "<datawarrior explanation>\n"
            + "Notes\n"
            + "</datawarrior explanation>\n"
            + "<datawarrior macroList>\n"
            + "</datawarrior macroList>\n"
            + "<column properties>\n"
            + "<columnName=\"A\">\n"
            + "<columnProperty=\"description\tTest\">\n"
            + "</column properties>\n"
            + "A\tB\n";
    for (int n : new int[] {-1, 1}) {
      var p = parser(head(2) + header + "a\tb\nc\td\n" + TEMPLATE, BUFFER);
      assertEquals((head(2) + header).lines().toList(), p.getHeadOrTail());
      var w = new StringWriter();
      var c = writer(w);
      c.setMasterCopy(p);
      assertArrayEquals(new String[] {"A", "B"}, c.getColumnTitles());
      assertEquals("Test", c.getColumnProperties("A").getProperty("description"));
      c.writeHeader(n);
      c.setRowValue("x", 1);
      c.writeCurrentRow();
      c.writeEnd();
      assertEquals(TEMPLATE.lines().toList(), p.getHeadOrTail());
      assertEquals(head(n) + header + "\tx\n" + TEMPLATE, output(w));
    }
  }

  private static String[][] raw(String s, boolean header, boolean smiles) {
    var p = parser(s, 1);
    try {
      return p.getRawData(header, smiles);
    } finally {
      p.close();
    }
  }

  @Test
  void rawProjection() throws Exception {
    String data = "Name\nA\nB\n";
    if (PIN) {
      assertThrows(NegativeArraySizeException.class, () -> raw(head(-1) + data, false, false));
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> raw(head(-1) + data, true, false));
      assertArrayEquals(new String[][] {{"A"}}, raw(head(1) + data, false, false));
      assertArrayEquals(new String[][] {{"A"}, {"B"}, {"B"}}, raw(head(3) + data, false, false));
    } else
      for (int n : new int[] {-1, 0, 1, 2, 3}) {
        assertArrayEquals(new String[][] {{"A"}, {"B"}}, raw(head(n) + data, false, false));
        assertArrayEquals(
            new String[][] {{"Name"}, {"A"}, {"B"}}, raw(head(n) + data, true, false));
      }
    String id = mol("C=O").getIDCode();
    for (boolean coords : new boolean[] {false, true}) {
      var w = new StringWriter();
      var c = writer(w);
      int k = c.addStructureColumn("One", null);
      if (coords) c.add2DCoordinatesColumn(k);
      int other = c.addStructureColumn("Two", null);
      int label = c.addAlphanumericalColumn("Label");
      c.writeHeader(1);
      c.setRowStructure(id, k);
      c.setRowStructure(id, other);
      c.setRowValue("a", label);
      c.writeCurrentRow();
      c.writeEnd();
      String text = output(w);
      assertArrayEquals(
          PIN
              ? new String[][] {{"Label", "One", "Two"}, {"a", id, id}}
              : new String[][] {{"One", "Two", "Label"}, {id, id, "a"}},
          raw(text, true, false));
      String only = text.replace("\tLabel\n", "\n").replace("\ta\n", "\n");
      if (coords && PIN)
        assertThrows(IndexOutOfBoundsException.class, () -> raw(only, true, false));
      else assertArrayEquals(new String[][] {{"One", "Two"}, {id, id}}, raw(only, true, false));
    }
  }

  @Test
  void rawControls() throws Exception {
    var w = new StringWriter();
    var c = writer(w);
    c.addAlphanumericalColumn("Label");
    c.addStructureColumn("Structure", null);
    c.add2DCoordinatesColumn(1);
    c.writeHeader(1);
    c.setRowValue("A", 0);
    c.setRowStructure(mol("C=O"), 1, 2);
    c.writeCurrentRow();
    c.writeEnd();
    for (boolean smiles : new boolean[] {false, true})
      for (boolean header : new boolean[] {false, true}) {
        var result = raw(output(w), header, smiles);
        assertEquals(header ? 2 : 1, result.length);
        if (header) assertArrayEquals(new String[] {"Label", "Structure"}, result[0]);
        var row = result[result.length - 1];
        assertEquals("A", row[0]);
        if (smiles) carbonyl(mol(row[1]));
        else carbonyl(new IDCodeParser().getCompactMolecule(row[1]));
      }
  }

  @Test
  void shortRows() {
    var p = parser(head(3) + "A\tB\tC\n1\told\tvalue\n2\n3\tnew\n", 1);
    assertTrue(p.next());
    assertTrue(p.next());
    assertEquals("2", p.getFieldData(0));
    assertEquals(PIN ? "old" : "", p.getFieldData(1));
    assertEquals(PIN ? "value" : "", p.getFieldData(2));
    assertTrue(p.next());
    assertEquals("new", p.getFieldData(1));
    assertEquals(PIN ? "value" : "", p.getFieldData(2));
    assertFalse(p.next());
    String id = mol("C=O").getIDCode();
    p =
        parser(
            head(2)
                + "<column properties>\n"
                + "<columnName=\"Mol\">\n"
                + "<columnProperty=\"specialType\tidcode\">\n"
                + "</column properties>\n"
                + "Name\tMol\n"
                + "1\t"
                + id
                + "\n2\n",
            1);
    assertTrue(p.next());
    carbonyl(p.getMolecule());
    assertTrue(p.next());
    assertEquals(PIN ? id : null, p.getIDCode());
    assertFalse(p.next());
  }

  @Test
  void paddedRows() {
    var p = parser(head(3) + "A\tB\nx\ty\nz\t\nw\tlast\textra\n", 1);
    for (var r : List.of("y", "", "last")) {
      assertTrue(p.next());
      assertEquals(r, p.getFieldData(1));
    }
    assertFalse(p.next());
  }

  @Test
  void wrongPrimary() throws Exception {
    for (boolean withMol : new boolean[] {false, true}) {
      var w = new StringWriter();
      var c = writer(w);
      int other = c.addAlphanumericalColumn("Structure");
      c.addColumnProperty(other, "specialType", "rxncode");
      if (withMol) c.addStructureColumn("Mol", null);
      c.writeHeader(1);
      var r = new Reaction();
      r.addReactant(mol("CO"));
      r.addProduct(mol("C=O"));
      String rxn = ReactionEncoder.encode(r, false)[0];
      String id = mol("C=O").getIDCode();
      c.setRowValue(rxn, other);
      if (withMol) c.setRowStructure(id, 1);
      c.writeCurrentRow();
      c.writeEnd();
      var p = parser(output(w), 1);
      assertTrue(p.next());
      assertEquals(PIN || withMol, p.hasStructures());
      assertEquals(PIN ? rxn : withMol ? id : null, p.getIDCode());
      if (!PIN && withMol) carbonyl(p.getMolecule());
      assertEquals(1, p.getReaction(true).getReactants());
      assertFalse(p.next());
    }
  }

  @Test
  void primaryControls() throws Exception {
    for (String second : List.of("Structure", "Another")) {
      var w = new StringWriter();
      var c = writer(w);
      c.addStructureColumn("Zed", null);
      c.addStructureColumn(second, null);
      c.writeHeader(1);
      String a = mol("O").getIDCode(), b = mol("C=O").getIDCode();
      c.setRowStructure(a, 0);
      c.setRowStructure(b, 1);
      c.writeCurrentRow();
      c.writeEnd();
      var p = parser(output(w), 1);
      assertTrue(p.next());
      assertEquals(second.equals("Structure") ? b : a, p.getIDCode());
      assertNull(p.getReaction(false));
      assertFalse(p.next());
    }
  }

  @Test
  void reaction() throws Exception {
    var rx = new Reaction();
    rx.addReactant(mol("[CH3:1][OH:2]"));
    rx.addProduct(mol("[CH2:1]=[O:2]"));
    rx.addCatalyst(mol("[Pd]"));
    var encoded = ReactionEncoder.encode(rx, false);
    assertNotNull(encoded[1]);
    assertNotNull(encoded[2]);
    assertNotNull(encoded[4]);
    var w = new StringWriter();
    var c = writer(w);
    for (String title : List.of("Rx", "Mapping", "XY")) c.addAlphanumericalColumn(title);
    c.addStructureColumn("Cat", null);
    c.addColumnProperty(0, "specialType", "rxncode");
    c.addColumnProperty(0, "catalystColumn", "Cat");
    c.addColumnProperty(1, "specialType", "atomMapping");
    c.addColumnProperty(1, "parent", "Rx");
    c.addColumnProperty(2, "specialType", "idcoordinates2D");
    c.addColumnProperty(2, "parent", "Rx");
    c.writeHeader(1);
    for (int i = 0; i < 3; i++) c.setRowValue(encoded[i], i);
    c.setRowStructure(encoded[4], 3);
    c.writeCurrentRow();
    c.writeEnd();
    var p = parser(output(w), 1);
    assertTrue(p.next());
    for (boolean coords : new boolean[] {true, false}) {
      var r = p.getReaction(coords);
      assertEquals(1, r.getReactants());
      assertEquals(1, r.getProducts());
      assertEquals(1, r.getCatalysts());
      assertEquals(46, r.getCatalyst(0).getAtomicNo(0));
      assertEquals(1, r.getReactant(0).getBondOrder(0));
      carbonyl(r.getProduct(0));
      for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++) {
          var m = r.getMolecule(i);
          assertEquals(m.getAtomicNo(j) == 6 ? 1 : 2, m.getAtomMapNo(j));
        }
    }
    assertFalse(p.next());
  }

  @Test
  void coordinateModes() throws Exception {
    for (int dimensions = 0; dimensions < 4; dimensions++) {
      var w = new StringWriter();
      var c = writer(w);
      c.addStructureColumn("Structure", null);
      boolean xy = (dimensions & 1) != 0, xyz = (dimensions & 2) != 0;
      int a = xy ? c.add2DCoordinatesColumn(0) : -1;
      int b = xyz ? c.add3DCoordinatesColumn("Pose", 0) : -1;
      c.writeHeader(1);
      c.setRowStructure(mol("C=O").getIDCode(), 0);
      if (xy) c.setRowCoordinates("xy", a);
      if (xyz) c.setRowCoordinates("xyz", b);
      c.writeCurrentRow();
      c.writeEnd();
      for (int mode :
          new int[] {
            MODE_COORDINATES_PREFER_2D,
            MODE_COORDINATES_PREFER_3D,
            MODE_COORDINATES_REQUIRE_2D,
            MODE_COORDINATES_REQUIRE_3D
          }) {
        var p = parser(output(w), mode | BUFFER);
        assertTrue(p.next());
        assertTrue(p.hasStructures());
        assertEquals(xy, p.hasStructureCoordinates2D());
        assertEquals(xyz, p.hasStructureCoordinates3D());
        String x = xy ? "xy" : null, y = xyz ? "xyz" : null;
        assertEquals(x, p.getCoordinates2D());
        assertEquals(y, p.getCoordinates3D());
        assertEquals(xyz ? "Pose" : null, p.getStructureCoordinates3DColumnName());
        String expected =
            switch (mode) {
              case 1 -> xy ? x : y;
              case 2 -> xyz ? y : x;
              case 3 -> x;
              default -> y;
            };
        assertEquals(expected != null, p.hasStructureCoordinates());
        assertEquals(expected, p.getCoordinates());
        p.close();
      }
    }
  }

  @Test
  void readerBom() {
    for (boolean explicit : new boolean[] {false, true}) {
      var reader = new StringReader("\ufeff" + head(1) + "A\nø\n");
      var p =
          explicit ? new DWARFileParser(new BufferedReader(reader), 1) : new DWARFileParser(reader);
      assertEquals(!PIN, p.isOpen());
      if (!PIN) {
        assertTrue(p.next());
        assertEquals("ø", p.getFieldData(0));
        assertFalse(p.next());
      }
      reader.close();
    }
  }

  @Test
  void fileInputs() throws Exception {
    Path f = dir.resolve("native.dwar");
    for (String bom : List.of("", "\ufeff")) {
      Files.writeString(f, bom + head(1) + "A\nø\n");
      for (var p :
          List.of(
              new DWARFileParser(f.toFile()),
              new DWARFileParser(f.toString()),
              new DWARFileParser(f.toFile(), 1),
              new DWARFileParser(f.toString(), 1))) {
        assertTrue(p.isOpen());
        assertEquals(1, p.getRowCount());
        assertTrue(p.next());
        assertEquals("ø", p.getFieldData(0));
        assertFalse(p.next());
      }
    }
    Files.delete(f);
    assertFalse(new DWARFileParser(f.toString()).isOpen());
    for (String data :
        List.of("", "invalid\n", head(2), head(1).replace("3.3", "4.0") + "Name\nTest\n")) {
      var p = new DWARFileParser(new StringReader(data));
      assertFalse(p.isOpen());
      assertFalse(p.next());
      assertEquals(-1, p.getSpecialFieldIndex("missing"));
      assertEquals(-1, p.getChildFieldIndex("missing", "idcode"));
    }
    var malformed = parser(head(1).replace("\"1\"", "\"invalid\"") + "A\n", 1);
    assertEquals(-1, malformed.getRowCount());
    assertFalse(malformed.next());
  }

  private static boolean open(Path path) throws IOException {
    try (var entries = Files.list(Path.of("/proc/self/fd"))) {
      Path actual = path.toRealPath();
      for (var fd : entries.toList()) {
        try {
          if (Files.readSymbolicLink(fd).equals(actual)) return true;
        } catch (NoSuchFileException closed) {
          // A different file descriptor may have been closed since the listing.
        }
      }
    }
    return false;
  }

  private static long collections() {
    return ManagementFactory.getGarbageCollectorMXBeans().stream()
        .mapToLong(GarbageCollectorMXBean::getCollectionCount)
        .sum();
  }

  @Test
  void invalidFile() throws Exception {
    for (int i = 0; i < 5; i++) {
      var f = Files.writeString(dir.resolve("invalid" + i + ".dwar"), "invalid\n");
      long start = collections();
      for (var p :
          List.of(
              new DWARFileParser(f.toFile()),
              new DWARFileParser(f.toString()),
              new DWARFileParser(f.toFile(), 1),
              new DWARFileParser(f.toString(), 1))) {
        assertFalse(p.isOpen());
        assertFalse(p.next());
        p.close();
      }
      if (!Files.isDirectory(Path.of("/proc/self/fd"))) return;
      boolean stillOpen = open(f);
      if (PIN && collections() != start) continue;
      assertEquals(PIN, stillOpen);
      return;
    }
    fail("No descriptor observation without intervening garbage collection");
  }

  private static String details(byte[] values) {
    return "<detail data>\n<detailID=\"5\">\n"
        + BinaryEncoder.toString(values, 8).replace("\r\n", "\n")
        + "</detail data>\n";
  }

  @Test
  void bufferedDetails() {
    for (byte[] data : List.of(new byte[0], new byte[] {42}, new byte[124])) {
      String tail = details(data) + TEMPLATE;
      var p = parser(head(1) + "A\none\n" + tail, MODE_EXTRACT_DETAILS | BUFFER);
      assertTrue(p.next());
      assertFalse(p.next());
      assertArrayEquals(data, p.getDetails().get("5"));
      String expected =
          PIN ? "<detail data>\n<detailID=\"5\">\n\n</detail data>\n" + TEMPLATE : tail;
      assertEquals(expected.lines().toList(), p.getHeadOrTail());
    }
  }

  @Test
  void detailModes() {
    byte[] data = {0, 1, 2, 3, 64, 127, -1, -128};
    String tail = details(data) + TEMPLATE;
    for (int flags : new int[] {0, MODE_EXTRACT_DETAILS, BUFFER}) {
      var p = parser(head(1) + "A\none\n" + tail, flags);
      assertTrue(p.next());
      assertFalse(p.next());
      if (flags == BUFFER) assertEquals(tail.lines().toList(), p.getHeadOrTail());
      else assertNull(p.getHeadOrTail());
      if (flags == MODE_EXTRACT_DETAILS) assertArrayEquals(data, p.getDetails().get("5"));
      else assertNull(p.getDetails());
    }
    for (String tailText :
        List.of(
            "<hitlist data>\n</hitlist data>\n",
            "<data dependent properties type=\"test\">\n</data dependent properties>\n")) {
      var p = parser(head(1) + "A\none\n" + tailText, BUFFER);
      assertTrue(p.next());
      assertFalse(p.next());
      assertEquals(tailText.lines().toList(), p.getHeadOrTail());
    }
  }

  @Test
  void stereochemistry() throws Exception {
    var w = new StringWriter();
    var c = writer(w);
    int id = c.addStructureColumn("Structure", null);
    int xy = c.add2DCoordinatesColumn(id);
    c.writeHeader(2);
    for (String s : List.of("[13CH3][C@H](F)Cl", "[13CH3][C@@H](F)Cl")) {
      c.setRowStructure(mol(s), id, xy);
      c.writeCurrentRow();
    }
    c.writeEnd();
    var p = parser(output(w), MODE_COORDINATES_REQUIRE_2D);
    var signs = new HashSet<Integer>();
    var codes = new HashSet<String>();
    for (int j = 0; j < 2; j++) {
      assertTrue(p.next());
      var m = p.getMolecule();
      m.ensureHelperArrays(Molecule.cHelperCIP);
      assertEquals(4, m.getAtoms());
      assertEquals(3, m.getBonds());
      assertFalse(m.is3D());
      int count = 0;
      for (int i = 0; i < 4; i++) {
        if (m.getAtomMass(i) == 13) {
          count++;
          assertEquals(6, m.getAtomicNo(i));
        }
        if (m.getConnAtoms(i) == 3) signs.add(m.getAtomCIPParity(i));
      }
      assertEquals(1, count);
      codes.add(p.getIDCode());
    }
    assertEquals(2, codes.size());
    assertEquals(Set.of(Molecule.cAtomCIPParityRorM, Molecule.cAtomCIPParitySorP), signs);
    assertFalse(p.next());
  }

  @Test
  void spatialCoordinates() throws Exception {
    var m = mol("C=O");
    m.setAtomX(0, 0);
    m.setAtomY(0, 0);
    m.setAtomZ(0, 1);
    m.setAtomX(1, 0);
    m.setAtomY(1, 0);
    m.setAtomZ(1, 2.23);
    var w = new StringWriter();
    var c = writer(w);
    int id = c.addStructureColumn("M", null);
    int pose = c.add3DCoordinatesColumn("Pose", id);
    c.writeHeader(1);
    c.setRowStructure(m, id, pose);
    c.writeCurrentRow();
    c.writeEnd();
    var p = parser(output(w), MODE_COORDINATES_REQUIRE_3D);
    assertTrue(p.next());
    var result = p.getMolecule();
    carbonyl(result);
    assertTrue(result.is3D());
    assertEquals(1.23, Math.abs(result.getAtomZ(0) - result.getAtomZ(1)), .001);
    assertFalse(p.next());
  }
}
