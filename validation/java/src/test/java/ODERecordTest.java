import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.DescriptorHandlerFFP512;
import com.actelion.research.chem.io.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ODERecordTest {
  private static final boolean PIN = true;
  @TempDir Path directory;

  private static StereoMolecule molecule(String smiles) throws Exception {
    StereoMolecule mol = new StereoMolecule();
    new SmilesParser().parse(mol, smiles);
    return mol;
  }

  private static void carbonyl(StereoMolecule m) {
    assertEquals(2, m.getAllAtoms());
    assertEquals(1, m.getAllBonds());
    assertEquals(2, m.getBondOrder(0));
    for (int atom = 0; atom < 2; atom++) {
      int z = m.getAtomicNo(atom);
      assertEquals(14 - z, m.getAtomicNo(1 - atom));
      assertTrue(z == 6 || z == 8);
      assertEquals(z == 6 ? 13 : 0, m.getAtomMass(atom));
    }
  }

  private static void ammonium(StereoMolecule m) {
    assertEquals(1, m.getAllAtoms());
    assertEquals(7, m.getAtomicNo(0));
    assertEquals(1, m.getAtomCharge(0));
    assertEquals(4, m.getImplicitHydrogens(0));
  }

  private static String prefix() {
    return "Sample\tIDCODE\tidcoordinates\tfingerprint"
        + SSSearcherWithIndex.cIndexVersion
        + "\tNote\n";
  }

  private static String rows() throws Exception {
    return prefix()
        + "A\t"
        + molecule("[13CH2]=O").getIDCode()
        + "\t\t\tfirst\nB\t"
        + molecule("[NH4+]").getIDCode()
        + "\t\t\tsecond\nC\t\t\t\t\n";
  }

  private static ODEFileParser read(String s) {
    return new ODEFileParser(new StringReader(s));
  }

  @Test
  void ordinaryRows() throws Exception {
    for (String footer :
        List.of(
            "",
            "<datawarrior properties>",
            "<column properties>",
            "<hitlist data>",
            "<detail data>")) {
      var parser = read(rows() + (footer.isEmpty() ? "" : footer + "\nextra\n"));
      assertArrayEquals(new String[] {"Sample", "Note"}, parser.getFieldNames());
      assertEquals(-1, parser.getFieldIndex("IDCODE"));
      assertEquals(1, parser.getFieldIndex("Note"));
      assertEquals(-1, parser.getRowCount());
      assertTrue(parser.next());
      assertEquals("A", parser.getFieldData(0));
      assertEquals("first", parser.getFieldData(1));
      assertNull(parser.getMoleculeName());
      carbonyl(parser.getMolecule());
      assertSame(parser.getMolecule(), parser.getMolecule());
      assertTrue(parser.next());
      assertEquals("B", parser.getFieldData(0));
      ammonium(parser.getMolecule());
      assertTrue(parser.next());
      assertEquals("C", parser.getFieldData(0));
      assertNull(parser.getMolecule());
      assertNull(parser.getCoordinates());
      assertNull(parser.getIndex());
      assertEquals("", parser.getFieldData(1));
      assertFalse(parser.next());
      assertFalse(parser.moreRecordsAvailable());
    }
  }

  @Test
  void fileAndHelper() throws Exception {
    File file = Files.writeString(directory.resolve("rows.ode"), rows()).toFile();
    for (var parser : List.of(new ODEFileParser(file), new ODEFileParser(file.getPath()))) {
      assertTrue(parser.next());
      carbonyl(parser.getMolecule());
      assertTrue(parser.next());
      ammonium(parser.getMolecule());
      assertTrue(parser.next());
      assertFalse(parser.next());
    }
    var helper =
        new CompoundFileHelper() {
          public String selectOption(String message, String title, String[] options) {
            assertArrayEquals(new String[] {"Sample", "Note"}, options);
            return "Sample";
          }

          public File selectFileToOpen(String title, int types) {
            throw new AssertionError();
          }

          public String selectFileToSave(String title, int type, String suggestion) {
            throw new AssertionError();
          }

          public void showMessage(String message) {
            throw new AssertionError(message);
          }
        };
    var list = helper.readStructuresFromFile(file, true);
    assertEquals(3, helper.getRecordCount());
    assertEquals(1, helper.getErrorCount());
    assertEquals(2, list.size());
    carbonyl(list.get(0));
    assertEquals("A", list.get(0).getName());
    ammonium(list.get(1));
    assertEquals("B", list.get(1).getName());
  }

  @Test
  void rowTransitions() throws Exception {
    for (boolean useNext : List.of(false, true)) {
      var parser = read(rows());
      assertTrue(useNext ? parser.next() : parser.moreRecordsAvailable());
      carbonyl(parser.getMolecule());
      assertTrue(parser.moreRecordsAvailable());
      assertEquals("second", parser.getFieldData(1));
      ammonium(new IDCodeParser().getCompactMolecule(parser.getIDCode()));
      if (PIN) carbonyl(parser.getMolecule());
      else ammonium(parser.getMolecule());
      assertTrue(parser.next());
      assertNull(parser.getMolecule());
      assertFalse(parser.moreRecordsAvailable());
    }
    var c = new Canonizer(molecule("[13CH2]=O"));
    var first = c.getIDCode() + "\t" + c.getEncodedCoordinates() + "\tmarker\tnote";
    var parser = read(prefix() + "A\t" + first + "\nB\nC\t" + first + "\n");
    assertTrue(parser.next());
    carbonyl(parser.getMolecule());
    assertTrue(parser.next());
    assertEquals("B", parser.getFieldData(0));
    if (PIN) {
      carbonyl(parser.getMolecule());
      assertEquals("marker", parser.getIndex());
      assertEquals(c.getEncodedCoordinates(), parser.getCoordinates());
      assertEquals("note", parser.getFieldData(1));
    } else {
      assertNull(parser.getIDCode());
      assertNull(parser.getMolecule());
      assertNull(parser.getIndex());
      assertNull(parser.getCoordinates());
      assertEquals("", parser.getFieldData(1));
    }
    assertTrue(parser.next());
    carbonyl(parser.getMolecule());
    assertFalse(parser.next());
  }

  @Test
  void legacyColumns() throws Exception {
    String id = molecule("[NH4+]").getIDCode();
    var table = read("fingerprint0.9\tname\tidcode\nunused\t42\t" + id + "\n");
    assertArrayEquals(new String[] {"name"}, table.getFieldNames());
    assertTrue(table.next());
    assertNull(table.getIndex());
    assertEquals("42", table.getFieldData(0));
    ammonium(table.getMolecule());
    assertFalse(table.next());
    var text = read("well\tnote\nB4\tpass\n");
    assertTrue(text.next());
    assertEquals("pass", text.getFieldData(1));
    assertNull(text.getIDCode());
    assertNull(text.getMolecule());
    assertFalse(text.next());
    assertEquals("Structure", ODEFileParser.extractValue("<columnName=\"Structure\">"));
    var legacy =
        read(
            "<column properties>\n"
                + "<columnName=\"Analyte\">\n"
                + "<columnProperty=\"isIDCode\ttrue\">\n"
                + "</column properties>\n"
                + "Analyte\tLot\n"
                + id
                + "\tB\n");
    assertArrayEquals(new String[] {"Lot"}, legacy.getFieldNames());
    assertTrue(legacy.next());
    ammonium(legacy.getMolecule());
    assertFalse(legacy.next());
  }

  private static String nativeTable(boolean pair) throws Exception {
    var out = new StringWriter();
    var writer = new DWARFileCreator(new BufferedWriter(out));
    int id = writer.addStructureColumn("Test lot", null);
    int xy = writer.add2DCoordinatesColumn(id);
    int fp = writer.addDescriptorColumn("FragFp", DescriptorHandlerFFP512.VERSION, id);
    int name = writer.addAlphanumericalColumn("Label");
    int second = pair ? writer.addStructureColumn("Additive", null) : -1;
    int otherXY = pair ? writer.add2DCoordinatesColumn(second) : -1;
    int otherFp =
        pair ? writer.addDescriptorColumn("FragFp", DescriptorHandlerFFP512.VERSION, second) : -1;
    writer.writeHeader(1);
    var mol = molecule("[13CH2]=O");
    writer.setRowStructure(mol, id, xy);
    writer.setRowValue("first-fp", fp);
    writer.setRowValue("B7", name);
    if (pair) {
      writer.setRowStructure(molecule("[NH4+]"), second, otherXY);
      writer.setRowValue("other-fp", otherFp);
    }
    writer.writeCurrentRow();
    writer.writeEnd();
    return out.toString();
  }

  private static void primary(ODEFileParser p) throws Exception {
    assertArrayEquals(new String[] {"Label"}, p.getFieldNames());
    assertEquals("B7", p.getFieldData(0));
    assertEquals("first-fp", p.getIndex());
    assertNotNull(p.getCoordinates());
    assertEquals(new Canonizer(molecule("[13CH2]=O")).getEncodedCoordinates(), p.getCoordinates());
    carbonyl(p.getMolecule());
    assertFalse(p.next());
  }

  @Test
  void singleStructure() throws Exception {
    var p = read(nativeTable(false));
    assertTrue(p.next());
    primary(p);
  }

  @Test
  void primaryColumn() throws Exception {
    var p = read(nativeTable(true));
    assertTrue(p.next());
    if (PIN) {
      ammonium(p.getMolecule());
      assertEquals("other-fp", p.getIndex());
      assertArrayEquals(
          new String[] {"Test lot", "idcoordinates2D", "FragFp", "Label"}, p.getFieldNames());
      assertFalse(p.next());
    } else primary(p);
    // In the second file the property blocks are in reverse order.
    String blocks =
        "<columnName=\"Additive\">\n<columnProperty=\"specialType\tidcode\">\n"
            + "<columnName=\"Test lot\">\n<columnProperty=\"specialType\tidcode\">\n";
    var q =
        read(
            "<column properties>\n"
                + blocks
                + "</column properties>\nTest lot\tAdditive\tLabel\n"
                + molecule("[13CH2]=O").getIDCode()
                + "\t"
                + molecule("[NH4+]").getIDCode()
                + "\tB7\n");
    assertTrue(q.next());
    carbonyl(q.getMolecule());
    assertArrayEquals(
        PIN ? new String[] {"Additive", "Label"} : new String[] {"Label"}, q.getFieldNames());
    assertFalse(q.next());
  }
}
