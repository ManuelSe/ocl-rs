import static com.actelion.research.chem.io.CompoundFileHelper.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.*;
import com.actelion.research.chem.reaction.Reaction;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.zip.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.parallel.ResourceLock;

class CompoundFilesTest {
  private static final boolean PIN = true;
  @TempDir Path dir;

  static class Headless extends CompoundFileHelper {
    File selected;
    String save, message, field;
    int asked, mask;

    public File selectFileToOpen(String title, int types) {
      mask = types;
      return selected;
    }

    public String selectFileToSave(String title, int type, String suggested) {
      mask = type;
      return save;
    }

    public void showMessage(String text) {
      message = text;
    }

    public String selectOption(String text, String title, String[] options) {
      asked++;
      return Arrays.asList(options).contains(field) ? field : null;
    }
  }

  private final Headless h = new Headless();
  private static final String MOL =
      "aldehyde\n  fixture\n\n"
          + "  2  1  0  0  0  0  0  0  0  0999 V2000\n"
          + "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
          + "    1.2500    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n"
          + "  1  2  2  0  0  0  0\nM  ISO  1   1  13\nM  END\n";
  private static final String SD = MOL + "> <Label>\n007\n\n$$$$\n";
  private static final String M2 =
      "@<TRIPOS>MOLECULE\n"
          + "A\n"
          + "1 0\n"
          + "SMALL\n"
          + "USER_CHARGES\n"
          + "@<TRIPOS>ATOM\n"
          + "1 C1 0 0 0 C.3 1 RES 0\n"
          + "@<TRIPOS>BOND\n";

  private File text(String name, String content) throws IOException {
    return Files.writeString(dir.resolve(name), content).toFile();
  }

  private File archive(String name) throws IOException {
    Path p = dir.resolve(name);
    try (OutputStream out = Files.newOutputStream(p);
        OutputStream compressed =
            name.endsWith(".gz") ? new GZIPOutputStream(out) : new ZipOutputStream(out)) {
      if (compressed instanceof ZipOutputStream zip) zip.putNextEntry(new ZipEntry("inside.sdf"));
      compressed.write(SD.getBytes(StandardCharsets.UTF_8));
    }
    return p.toFile();
  }

  private static void graph(StereoMolecule m) {
    assertEquals(2, m.getAllAtoms());
    assertEquals(1, m.getAllBonds());
    assertEquals(2, m.getBondOrder(0));
    int c = m.getAtomicNo(0) == 6 ? 0 : 1;
    assertEquals(6, m.getAtomicNo(c));
    assertEquals(13, m.getAtomMass(c));
    assertEquals(8, m.getAtomicNo(1 - c));
  }

  private static void decode(String code) {
    graph(new IDCodeParser().getCompactMolecule(code));
  }

  @Test
  @ResourceLock("CompoundFileHelper.directory")
  void directoryAndCancel() {
    File saved = getCurrentDirectory();
    try {
      setCurrentDirectory(dir.toFile());
      assertEquals(dir.toFile(), getCurrentDirectory());
    } finally {
      setCurrentDirectory(saved);
    }
    assertNull(h.readIDCodesFromFile(null));
    assertNull(h.readStructuresFromFile(null, true));
    assertNull(h.readIDCodesFromFile());
    assertEquals(cFileTypeCompoundFiles, h.mask);
    assertNull(h.readStructuresFromFile(true));
    assertEquals(cFileTypeCompoundFiles, h.mask);
    assertNull(h.readIDCodesWithNamesFromFile(null, true));
    assertEquals(0, h.asked);
  }

  @Test
  void readControls() throws Exception {
    File mol = text("carbon.MOL", MOL);
    graph(h.readStructuresFromFile(mol, true).get(0));
    decode(h.readIDCodesFromFile(mol).get(0));
    String[] row = h.readIDCodesWithNamesFromFile(mol, true).get(0);
    assertEquals("aldehyde", row[1]);
    assertTrue(row[0].contains(" "));
    decode(row[0]);
    for (File file :
        List.of(text("carbon.SDF", SD), archive("carbon.sdf.gz"), archive("carbon.sdf.zip"))) {
      h.selected = file;
      h.field = "Label";
      h.asked = 0;
      var result = h.readStructuresFromFile(true);
      assertEquals(1, result.size());
      graph(result.get(0));
      assertEquals("007", result.get(0).getName());
      assertEquals(1, h.asked);
      assertEquals(1, h.getRecordCount());
      assertEquals(0, h.getErrorCount());
      String code = h.readIDCodesFromFile().get(0);
      assertFalse(code.contains(" "));
      decode(code);
      row = h.readIDCodesWithNamesFromFile(null, true).get(0);
      assertEquals("007", row[1]);
      assertTrue(row[0].startsWith(code + " "));
      decode(row[0]);
      h.field = null;
      assertEquals("aldehyde", h.readStructuresFromFile(file, true).get(0).getName());
    }
  }

  @Test
  void multipleDots() throws Exception {
    for (File file :
        List.of(
            text("batch.1.MOL", MOL),
            text("batch.1.sdf", SD),
            archive("batch.1.sdf.gz"),
            archive("batch.1.sdf.zip"))) {
      if (PIN) {
        assertThrows(NullPointerException.class, () -> h.readIDCodesFromFile(file));
        assertThrows(NullPointerException.class, () -> h.readStructuresFromFile(file, true));
      } else {
        decode(h.readIDCodesFromFile(file).get(0));
        graph(h.readStructuresFromFile(file, true).get(0));
        decode(h.readIDCodesWithNamesFromFile(file, true).get(0)[0]);
      }
    }
  }

  @Test
  void dataWarrior() throws Exception {
    String code = h.readIDCodesFromFile(text("source.mol", MOL)).get(0);
    String body = "idcode\tLabel\n" + code + "\t008\n" + code + "\t009\n";
    String header =
        "<datawarrior-fileinfo>\n"
            + "</datawarrior-fileinfo>\n"
            + "<column properties>\n"
            + "<columnName=\"idcode\">\n"
            + "<columnProperty=\"specialType\tidcode\">\n"
            + "</column properties>\n";
    for (File file : List.of(text("a.ode", body), text("a.dwar", header + body))) {
      h.field = "Label";
      var rows = h.readIDCodesWithNamesFromFile(file, false);
      assertEquals(2, h.getRecordCount());
      assertEquals(0, h.getErrorCount());
      assertArrayEquals(new String[] {code, "008"}, rows.get(0));
      assertArrayEquals(new String[] {code, "009"}, rows.get(1));
      graph(h.readStructuresFromFile(file, true).get(1));
    }
    File mixed = text("mixed.dwar", header + "idcode\tLabel\n\tmissing\n" + code + "\tpresent\n");
    assertEquals(List.of(code), h.readIDCodesFromFile(mixed));
    assertEquals(2, h.getRecordCount());
    assertEquals(1, h.getErrorCount());
    assertEquals(1, h.readStructuresFromFile(mixed, false).size());
    assertEquals(1, h.getErrorCount());
    assertEquals(1, h.readIDCodesFromFile(text("good.sdf", SD)).size());
    assertEquals(0, h.getErrorCount());
  }

  @Test
  void reactionSave() throws Exception {
    Reaction reaction = new Reaction();
    reaction.addReactant(new SmilesParser().parseMolecule("C=O"));
    reaction.addProduct(new SmilesParser().parseMolecule("CO"));
    h.saveRXNFile(reaction);
    assertEquals(cFileTypeRXN, h.mask);
    assertNull(h.message);
    Path output = Files.createDirectory(dir.resolve("batch.a"));
    for (String name : List.of("one", "two.RXN")) {
      h.save = output.resolve(name).toString();
      h.saveRXNFile(reaction);
      Path actual = output.resolve(name.equals("one") ? "one.rxn" : name);
      assertTrue(Files.readString(actual).startsWith("$RXN"));
      Reaction read = new RXNFileParser().getReaction(actual.toFile(), true);
      assertEquals(1, read.getReactants());
      assertEquals(1, read.getProducts());
      assertEquals(2, read.getReactant(0).getBondOrder(0));
      assertEquals(1, read.getProduct(0).getBondOrder(0));
    }
    h.save = output.resolve("bad.txt").toString();
    h.saveRXNFile(reaction);
    assertFalse(Files.exists(Path.of(h.save)));
    assertTrue(h.message.contains("extension"));
    h.save = output.resolve("absent/sub").toString();
    h.saveRXNFile(reaction);
    assertTrue(h.message.startsWith("IOException"));
  }

  @Test
  void groupedControl() throws Exception {
    var rows =
        new Mol2FileParser()
            .loadGroup(
                text("many.mol2", M2 + M2.replace("\nA\n", "\nB\n").replace("C.3", "O.3"))
                    .getPath());
    assertEquals(2, rows.size());
    assertEquals(6, rows.get(0).getAtomicNo(0));
    assertEquals(8, rows.get(1).getAtomicNo(0));
  }

  // The working directory and selected subdirectory are both synthetic.
  public static class Selected {
    public static void main(String[] args) throws Exception {
      Headless helper = new Headless();
      File f = new File("chosen/same.mol2");
      for (var row : helper.readStructuresFromFile(f, false))
        System.out.print(row.getName() + row.getAtomicNo(0));
      System.out.print("/");
      for (var row : helper.readIDCodesFromFile(f))
        System.out.print(new IDCodeParser().getCompactMolecule(row).getAtomicNo(0));
      System.out.print("/");
      for (var row : helper.readIDCodesWithNamesFromFile(f, false)) System.out.print(row[1]);
    }
  }

  @Test
  void selectedGroup() throws Exception {
    Files.createDirectory(dir.resolve("chosen"));
    text("same.mol2", M2.replace("\nA\n", "\nX\n").replace("C.3", "N.3"));
    File target = text("chosen/same.mol2", M2 + M2.replace("\nA\n", "\nB\n").replace("C.3", "O.3"));
    assertEquals(cFileTypeMOL2, getFileType(target));
    var group = new Mol2FileParser().loadGroup(target.getPath());
    assertEquals(2, group.size());
    assertEquals("A", group.get(0).getName());
    assertEquals("B", group.get(1).getName());
    assertEquals(PIN ? "X7/7/X" : "A6B8/68/AB", process(Selected.class));
  }

  private String process(Class<?> check) throws Exception {
    Set<String> paths = new LinkedHashSet<>();
    for (Class<?> t :
        List.of(
            CompoundFilesTest.class,
            CompoundFileHelper.class,
            CompoundFileFilter.class,
            SDFileParser.class,
            Mol2FileParser.class,
            StereoMolecule.class))
      paths.add(Path.of(t.getProtectionDomain().getCodeSource().getLocation().toURI()).toString());
    Process process =
        new ProcessBuilder(
                Path.of(System.getProperty("java.home"), "bin", "java").toString(),
                "-Djava.awt.headless=true",
                "-Duser.home=" + dir,
                "-Duser.language=tr",
                "-Duser.country=TR",
                "-cp",
                String.join(File.pathSeparator, paths),
                check.getName())
            .directory(dir.toFile())
            .start();
    try {
      assertTrue(process.waitFor(20, TimeUnit.SECONDS));
      assertEquals(0, process.exitValue());
      return new String(process.getInputStream().readAllBytes(), StandardCharsets.UTF_8);
    } finally {
      process.destroyForcibly();
    }
  }

  private void formats(int types, String... extensions) {
    assertArrayEquals(extensions, getExtensions(types));
    assertEquals(extensions[0], getExtension(types));
    for (String ext : extensions) {
      File f = dir.resolve("entry" + ext.toUpperCase(Locale.ROOT)).toFile();
      assertEquals(types, getFileType(f));
      assertEquals(types, getFileType(f.getPath()));
      assertEquals(ext.substring(1), getExtension(f));
      assertEquals("entry", removePathAndExtension(f.getPath()));
      if (types != cFileTypePDBGZ && types != cFileTypeMMCIFGZ) {
        for (boolean save : new boolean[] {true, false})
          assertTrue(createFileFilter(types, save).accept(f));
      }
    }
  }

  @Test
  void formatMap() {
    formats(cFileTypeDataWarrior, ".dwar");
    formats(cFileTypeDataWarriorQuery, ".dwaq");
    formats(cFileTypeDataWarriorMacro, ".dwam");
    formats(cFileTypeDataWarriorTemplate, ".dwat");
    formats(cFileTypeSOM, ".dwas");
    formats(cFileTypeTextTabDelimited, ".txt", ".tsv");
    formats(cFileTypeTextAnyCSV, ".csv");
    formats(cFileTypeRXN, ".rxn");
    formats(cFileTypeSD, ".sdf");
    formats(cFileTypeRD, ".rdf");
    formats(cFileTypeSDGZ, ".sdf.gz");
    formats(cFileTypeSDZIP, ".sdf.zip");
    formats(cFileTypeJPG, ".jpeg", ".jpg");
    formats(cFileTypeGIF, ".gif");
    formats(cFileTypePNG, ".png");
    formats(cFileTypeSVG, ".svg");
    formats(cFileTypeMOL, ".mol");
    formats(cFileTypeMOL2, ".mol2");
    formats(cFileTypePDB, ".pdb");
    formats(cFileTypeMMCIF, ".cif", ".mmcif");
    formats(cFileTypePDBGZ, ".pdb.gz");
    formats(cFileTypeMMCIFGZ, ".cif.gz", ".mmcif.gz");
    formats(cFileTypeMMTF, ".mmtf");
    assertEquals("", getExtension(cFileTypeUnknown));
    assertEquals(cFileTypeUnknown, getFileType((File) null));
    assertNull(getExtension((File) null));
  }

  @Test
  void legacyFilters() {
    for (String ext : List.of("ode", "odt", "odq", "som")) {
      File f = dir.resolve("entry." + ext).toFile();
      int mask = getFileType(f);
      assertNotEquals(cFileTypeUnknown, mask);
      assertTrue(createFileFilter(mask, false).accept(f));
      assertFalse(createFileFilter(mask, true).accept(f));
    }
    for (int mask :
        new int[] {
          cFileTypeDataWarriorCompatibleData,
          cFileTypeDataWarriorTemplateContaining,
          cFileTypePictureFile
        }) assertFalse(createFileFilter(mask, false).getDescription().isEmpty());
  }

  @Test
  void pathControl() {
    for (String file : List.of("plain", "plain.", "plain.gz", "plain.unknown")) {
      String name = dir.resolve("dotted.folder").resolve(file).toString();
      assertEquals(cFileTypeUnknown, getFileType(name));
      assertEquals(name, removeExtension(name));
      assertEquals(file, removePathAndExtension(name));
    }
    assertEquals("batch.1", removeExtension("batch.1.MOL"));
    assertEquals("batch.1", removePathAndExtension("batch.1.MOL"));
  }

  @Test
  void jointRemoval() {
    for (String ext : List.of(".SDF.GZ", ".sdf.zip", ".pdb.gz", ".cif.gz", ".mmcif.gz")) {
      String stem = dir.resolve("batch.1").toString();
      assertEquals("batch.1", removePathAndExtension(stem + ext));
      assertEquals(
          PIN ? stem + ext.substring(0, ext.lastIndexOf('.')) : stem, removeExtension(stem + ext));
    }
  }

  @Test
  void maskControl() {
    assertEquals(List.of(".txt", ".tsv", ".csv"), h.getExtensionList(cFileTypeTextAny));
    assertEquals(List.of(".sdf", ".rdf"), h.getExtensionList(cFileTypeSD | cFileTypeRD));
    assertEquals(List.of(".sdf.gz"), h.getExtensionList(cFileTypeSDGZ));
  }

  @Test
  void highBits() {
    int high = cFileTypeSDZIP | cFileTypePDBGZ | cFileTypeMMCIFGZ;
    assertEquals(
        PIN ? List.of() : List.of(".sdf.zip", ".pdb.gz", ".cif.gz", ".mmcif.gz"),
        h.getExtensionList(high));
    assertEquals(PIN ? 4 : 7, h.getExtensionList(cFileTypeProtein).size());
  }

  @Test
  void proteinControl() {
    assertEquals(7, getExtensions(cFileTypeProtein).length);
    for (boolean save : new boolean[] {true, false}) {
      var filter = createFileFilter(cFileTypeProtein, save);
      for (String ext : getExtensions(cFileTypeProtein))
        assertTrue(filter.accept(dir.resolve("sample" + ext).toFile()));
      assertFalse(filter.accept(dir.resolve("sample.sdf.gz").toFile()));
    }
  }

  @Test
  void compressedSubset() {
    for (boolean save : new boolean[] {true, false})
      for (int base : new int[] {cFileTypeMOL, cFileTypePDB | cFileTypeMMCIF}) {
        var pdb = createFileFilter(base | cFileTypePDBGZ, save);
        var cif = createFileFilter(base | cFileTypeMMCIFGZ, save);
        for (String ext : List.of(".cif.gz", ".mmcif.gz", ".pdb.gz")) {
          File file = dir.resolve("entry" + ext).toFile();
          assertEquals(!PIN && ext.equals(".pdb.gz"), pdb.accept(file));
          assertEquals(!PIN && !ext.equals(".pdb.gz"), cif.accept(file));
        }
      }
    if (!PIN)
      for (int mask : new int[] {cFileTypePDBGZ, cFileTypeMMCIFGZ}) {
        var f = createFileFilter(mask, false);
        assertFalse(f.accept(dir.resolve("entry.txt").toFile()));
        for (String ext : getExtensions(mask))
          assertTrue(f.accept(dir.resolve("entry" + ext).toFile()));
      }
  }

  @Test
  void filterControl() {
    var filter = new CompoundFileFilter(new String[] {"mol", "sdf.gz", "MOL"}, "Data");
    assertTrue(filter.accept(dir.toFile()));
    assertFalse(filter.accept(null));
    assertTrue(filter.accept(dir.resolve("x.SDF.gz").toFile()));
    assertFalse(filter.accept(dir.resolve("x.sdf").toFile()));
    assertEquals("mol", filter.getExtension(new File("x.MOL")));
    assertTrue(filter.isExtensionListInDescription());
    assertEquals("Data (mol, sdf.gz)", filter.getDescription());
    filter.addExtension("cif");
    assertEquals("Data (cif, mol, sdf.gz)", filter.getDescription());
    filter.setExtensionListInDescription(false);
    assertEquals("Data", filter.getDescription());
    filter.setDescription("New");
    assertEquals("New", filter.getDescription());
  }

  @Test
  void dottedFilter() {
    for (var f :
        List.of(
            new CompoundFileFilter(".Mol"),
            new CompoundFileFilter(".mol", "Data"),
            new CompoundFileFilter(new String[] {".MOL"}))) {
      assertEquals(!PIN, f.accept(dir.resolve("x.MOL").toFile()));
      f.addExtension(".sdf.gz");
      assertEquals(!PIN, f.accept(dir.resolve("x.sdf.gz").toFile()));
      f.addExtension("mol");
      assertEquals(!PIN, f.getDescription().endsWith("(mol, sdf.gz)"));
    }
  }

  @Test
  void directoryControl() {
    var f = createFileFilter(cFileTypeDirectory, false);
    assertTrue(f.accept(dir.toFile()));
    assertFalse(f.accept(dir.resolve("x.sdf").toFile()));
  }

  @Test
  void emptyFilter() {
    var f = new CompoundFileFilter();
    var folders = createFileFilter(cFileTypeDirectory, false);
    assertFalse(createFileFilter(0, false).accept(dir.resolve("x.sdf").toFile()));
    assertEquals(!PIN, f.accept(dir.resolve("sample").toFile()));
    assertEquals(!PIN, f.accept(dir.resolve("sample.other").toFile()));
    assertEquals(PIN, new CompoundFileFilter("mol").accept(dir.resolve(".hidden.mol").toFile()));
    if (PIN) {
      assertThrows(NoSuchElementException.class, f::getDescription);
      assertThrows(NoSuchElementException.class, folders::getDescription);
    } else {
      assertEquals("All files", f.getDescription());
      assertEquals("Directories", folders.getDescription());
      assertFalse(f.accept(dir.resolve(".hidden").toFile()));
      f.setDescription("Custom");
      assertEquals("Custom", f.getDescription());
    }
  }

  @Test
  void descriptionControl() {
    var f = new CompoundFileFilter("sdf");
    f.addDescription("Records");
    f.addDescription("Tables");
    assertEquals("Records, Tables (sdf)", f.getDescription());
  }

  @Test
  void cachedDescription() {
    var f = new CompoundFileFilter("sdf", "Records");
    assertEquals("Records (sdf)", f.getDescription());
    f.addDescription("Tables");
    assertEquals(PIN ? "Records (sdf)" : "Records, Tables (sdf)", f.getDescription());
    f.setExtensionListInDescription(false);
    assertEquals("Records, Tables", f.getDescription());
    f.addDescription("Files");
    assertEquals(PIN ? "Records, Tables" : "Records, Tables, Files", f.getDescription());
  }

  public static class LocaleCheck {
    public static void main(String[] args) {
      File f = new File("example.SDF.ZIP");
      System.out.print(getFileType("A.CIF") == cFileTypeMMCIF);
      System.out.print("/" + new CompoundFileFilter("GIF").accept(new File("a.gif")));
      System.out.print("/" + new CompoundFileFilter("gif").accept(new File("a.GIF")));
      for (SDFileParser p : List.of(new SDFileParser(f), new SDFileParser(f.getPath()))) {
        System.out.print("/" + (p.next() && p.getMolecule() != null));
        p.close();
      }
    }
  }

  @Test
  void caseControl() {
    assertEquals(cFileTypeMMCIF, getFileType("entry.cif"));
    assertTrue(new CompoundFileFilter("gif").accept(dir.resolve("entry.gif").toFile()));
  }

  @Test
  void localeCase() throws Exception {
    var parser = new SDFileParser(archive("control.sdf.zip"));
    try {
      assertTrue(parser.next());
      graph(parser.getMolecule());
    } finally {
      parser.close();
    }
    archive("example.SDF.ZIP");
    assertEquals(
        PIN ? "false/false/false/false/false" : "true/true/true/true/true",
        process(LocaleCheck.class));
  }
}
