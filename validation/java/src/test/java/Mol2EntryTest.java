import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.io.*;
import java.io.*;
import java.lang.management.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.zip.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.parallel.ResourceLock;
import org.junit.jupiter.api.parallel.Resources;

@ResourceLock(Resources.LOCALE)
class Mol2EntryTest {
  private static final boolean PIN = true;
  @TempDir Path dir;
  private static final String FIRST = "@<TRIPOS>MOLECULE\n",
      ATOMS = "@<TRIPOS>ATOM\n",
      BONDS = "@<TRIPOS>BOND\n";
  private static final String ONE = "1 C1 1.25 -2.5 3.75 C.3 1 RES 0.25\n";

  private static String record(String title, String atoms, String bonds) {
    return FIRST
        + title
        + "\n"
        + atoms.lines().count()
        + " "
        + bonds.lines().count()
        + "\nSMALL\nUSER_CHARGES\n"
        + ATOMS
        + atoms
        + BONDS
        + bonds;
  }

  private static String single(String s) {
    return record(s, ONE, "");
  }

  private static List<Molecule3D> read(String s, int from, int to) throws Exception {
    try (var r = new StringReader(s)) {
      return new Mol2FileParser().loadGroup("x.mol2", r, from, to);
    }
  }

  private static Molecule3D first(String s) throws Exception {
    try (var r = new StringReader(s)) {
      return new Mol2FileParser().load("x.mol2", r);
    }
  }

  private static String save(Molecule3D m) throws Exception {
    var text = new StringWriter();
    new Mol2FileParser().save(m, text);
    return text.toString().replace("\r\n", "\n");
  }

  private static String[] atom(String s) {
    return s.split(ATOMS)[1].split("\n")[0].trim().split("\\s+");
  }

  private static void point(Molecule3D m, int i, double x, double y, double z) {
    assertEquals(x, m.getAtomX(i), 0.);
    assertEquals(y, m.getAtomY(i), 0.);
    assertEquals(z, m.getAtomZ(i), 0.);
  }

  @Test
  void axes() throws Exception {
    var m = first(single("sample"));
    point(m, 0, 1.25, 2.5, -3.75);
    var image = save(m);
    String[] row = atom(image);
    assertEquals("1.2500", row[2]);
    assertEquals(PIN ? "2.5000" : "-2.5000", row[3]);
    assertEquals(PIN ? "-3.7500" : "3.7500", row[4]);
    var copy = first(image);
    point(copy, 0, 1.25, PIN ? -2.5 : 2.5, PIN ? 3.75 : -3.75);
    point(m, 0, 1.25, 2.5, -3.75);
    point(first(save(copy)), 0, 1.25, 2.5, -3.75);
  }

  @Test
  void atomFields() throws Exception {
    var m =
        first(
            record(
                "carbonyl",
                "42 C2 1.25 -2.5 3.75 C.2 4 LIG 0.3\n7 O 2.45 -2.5 3.75 O.2 4 LIG -0.3\n",
                "5 7 42 2\n"));
    assertEquals("carbonyl", m.getName());
    assertEquals(2, m.getAllAtoms());
    assertEquals(1, m.getAllBonds());
    assertEquals(2, m.getBondOrder(0));
    assertEquals(Set.of(0, 1), Set.of(m.getBondAtom(0, 0), m.getBondAtom(1, 0)));
    for (int i = 0; i < 2; i++) {
      assertEquals(i == 0 ? 6 : 8, m.getAtomicNo(i));
      assertEquals(0, m.getAtomCharge(i));
      assertEquals(i == 0 ? "C2" : "O", m.getAtomName(i));
      assertEquals("4", m.getAtomChainId(i));
      assertEquals("LIG", m.getAtomAmino(i));
      assertEquals(i == 0 ? .3 : -.3, m.getPartialCharge(i));
      assertTrue(m.isAtomFlag(i, Molecule3D.LIGAND));
      point(m, i, i == 0 ? 1.25 : 2.45, 2.5, -3.75);
    }
  }

  @Test
  void locale() throws Exception {
    var m = first(single("name"));
    var saved = Locale.getDefault(Locale.Category.FORMAT);
    try {
      for (Locale locale : List.of(Locale.FRANCE, Locale.GERMANY, Locale.US)) {
        Locale.setDefault(Locale.Category.FORMAT, locale);
        var text = save(m);
        boolean comma = PIN && !locale.equals(Locale.US);
        assertEquals(comma ? "1,2500" : "1.2500", atom(text)[2]);
        if (comma)
          assertTrue(
              assertThrows(Exception.class, () -> first(text))
                  .getMessage()
                  .startsWith("Invalid number"));
        else assertEquals(.25, first(text).getPartialCharge(0));
      }
    } finally {
      Locale.setDefault(Locale.Category.FORMAT, saved);
    }
  }

  @Test
  void chargeTypes() throws Exception {
    var m = first(single("m"));
    var types =
        "NO_CHARGES DEL_RE GASTEIGER GAST_HUCK HUCKEL PULLMAN GAUSS80_CHARGES AMPAC_CHARGES MULLIKEN_CHARGES DICT_CHARGES MMFF94_CHARGES USER_CHARGES"
            .split(" ");
    for (int i = 0; i < types.length; i++) {
      assertEquals(types[i], Mol2FileParser.getChargeType(i));
      var w = new StringWriter();
      new Mol2FileParser().save(List.of(m), i, w);
      assertEquals(types[i], w.toString().lines().toList().get(4));
      assertEquals(.25, first(w.toString()).getPartialCharge(0));
    }
    assertNull(Mol2FileParser.getChargeType(-1));
    assertNull(Mol2FileParser.getChargeType(12));
  }

  @Test
  void fullWidth() throws Exception {
    for (int kind = 0; kind < 3; kind++) {
      var m = first(single("name"));
      if (kind == 0) {
        m.setAtomName(0, "CARBON01");
        m.setAtomX(0, -1234.5678);
      }
      if (kind == 1) {
        m.setAtomY(0, 12345.6789);
      }
      if (kind == 2) {
        m.setAtomAmino(0, "LONGRESIDUE");
        m.setPartialCharge(0, -.125);
      }
      var text = save(m);
      assertEquals(PIN ? 8 : 9, atom(text).length);
      if (PIN && kind < 2) assertThrows(Exception.class, () -> first(text));
      else {
        var after = first(text);
        assertEquals(m.getAtomX(0), after.getAtomX(0));
        assertEquals(m.getAtomName(0), after.getAtomName(0));
        assertEquals(PIN ? 0. : m.getPartialCharge(0), after.getPartialCharge(0));
      }
    }
  }

  private static Molecule3D ring(boolean aromatic, boolean h) {
    var m = new Molecule3D();
    int start = h ? 1 : 0;
    if (h) {
      m.addAtom(1);
      m.setAtomName(0, "H1");
      m.setPartialCharge(0, .125);
    }
    for (int i = 0; i < 6; i++) {
      m.addAtom(6);
      m.setAtomName(start + i, "C" + i);
    }
    for (int i = 0; i < 6; i++)
      m.addBond(
          start + i,
          start + (i + 1) % 6,
          aromatic && i % 2 == 1 ? Molecule.cBondTypeDouble : Molecule.cBondTypeSingle);
    if (h) m.addBond(0, 1, Molecule.cBondTypeSingle);
    return m;
  }

  private static long aromaticRows(String s) {
    return s.lines().filter(x -> x.contains(" C.ar ")).count();
  }

  @Test
  void helperState() throws Exception {
    var raw = read(single("first") + single("second"), -1, -1);
    if (PIN) assertThrows(NullPointerException.class, () -> save(raw.get(0)));
    else assertEquals("first", first(save(raw.get(0))).getName());
    for (boolean h : new boolean[] {false, true}) {
      var m = ring(true, h);
      int n = m.getAllAtoms();
      String encoded = save(m);
      assertEquals(PIN ? 0 : 6, aromaticRows(encoded));
      if (h) {
        assertEquals(1, m.getAtomicNo(0));
        assertEquals("H1", m.getAtomName(0));
        assertEquals(.125, m.getPartialCharge(0));
        assertEquals("H", atom(encoded)[5]);
      }
      assertEquals(n, m.getAllAtoms());
      assertEquals(0, m.getHelperArrayStatus());
      m.ensureHelperArrays(Molecule.cHelperNeighbours);
      if (PIN) assertThrows(NullPointerException.class, () -> save(m));
      else assertEquals(6, aromaticRows(save(m)));
      m.ensureHelperArrays(Molecule.cHelperRings);
      assertEquals(6, aromaticRows(save(m)));
      m.setBondType(1, Molecule.cBondTypeSingle);
      assertEquals(PIN ? 6 : 0, aromaticRows(save(m)));
    }
  }

  @Test
  void aromaticity() throws Exception {
    var atoms = new StringBuilder();
    var bonds = new StringBuilder();
    for (int i = 1; i <= 6; i++) {
      atoms.append(i + " C" + i + " " + i + " 0 0 C.ar 1 R 0\n");
      bonds.append(i + " " + i + " " + (i % 6 + 1) + " ar\n");
    }
    String s = record("ring", atoms.toString(), bonds.toString());
    for (var m : read(s + s, -1, -1)) {
      m.ensureHelperArrays(Molecule.cHelperRings);
      assertEquals(6, m.getAllAtoms());
      assertEquals(6, m.getAllBonds());
      int order = 0;
      for (int j = 0; j < 6; j++) {
        assertTrue(m.isAromaticAtom(j));
        assertEquals(0, m.getAtomCharge(j));
        order += m.getBondOrder(j);
      }
      assertEquals(9, order);
      assertEquals(6, aromaticRows(save(m)));
    }
    var saturated = ring(false, false);
    saturated.ensureHelperArrays(Molecule.cHelperRings);
    assertEquals(0, aromaticRows(save(saturated)));
  }

  @Test
  void ranges() throws Exception {
    String group = single("one") + single("two") + single("three");
    List<String> names = List.of("one", "two", "three");
    for (int from : new int[] {-1, 0, 1, 2, 3, 4})
      for (int to : new int[] {-1, 0, 1, 2, 3, 4}) {
        if (PIN && from > 0) assertThrows(NullPointerException.class, () -> read(group, from, to));
        else {
          int start = Math.max(0, Math.min(3, from)), end = to < 0 ? 3 : Math.min(3, to);
          var result = read(group, from, to);
          assertEquals(
              names.subList(start, Math.max(start, end)),
              result.stream().map(Molecule3D::getName).toList());
          for (var m : result) assertEquals(1, m.getAllAtoms());
        }
      }
    if (PIN) assertThrows(NullPointerException.class, () -> first(""));
    else {
      assertNull(first(""));
      assertTrue(read("", -1, -1).isEmpty());
    }
    String left = record("a", "5 C1 0 0 0 C.3\n6 C2 1 0 0 C.3\n", "1 5 6 1\n");
    String right = record("b", "1 C1 0 0 0 C.3\n2 C2 1 0 0 C.3\n", "1 5 2 1\n");
    assertEquals(0, first(right).getAllBonds());
    assertEquals(PIN ? 1 : 0, read(left + right, -1, -1).get(1).getAllBonds());
  }

  @Test
  void comments() throws Exception {
    String s = record("methane", ONE, "");
    for (var comment : List.of("# note\n", "\n", "   \n")) {
      String inserted = s.replace(ATOMS, ATOMS + comment);
      if (PIN) assertThrows(Exception.class, () -> first(inserted));
      else assertEquals("C1", first(inserted).getAtomName(0));
    }
    String extra = s + "# comment with three words\n" + single("next");
    if (PIN) assertThrows(NumberFormatException.class, () -> read(extra, -1, -1));
    else assertEquals(2, read(extra, -1, -1).size());
  }

  @Test
  void bondTypes() throws Exception {
    String a = "7 C1 1 0 0 C.3\n8 C2 2 0 0 C.3\n";
    for (String t : List.of("1", "2", "3", "am", "un", "nc", "du")) {
      var m = first(record("test", a, "1 7 8 " + t + "\n"));
      if (List.of("un", "nc", "du").contains(t)) assertEquals(0, m.getAllBonds());
      else assertEquals(t.equals("am") ? 1 : Integer.parseInt(t), m.getBondOrder(0));
    }
    assertThrows(RuntimeException.class, () -> first(record("test", a, "1 7 8 5\n")));
    assertTrue(
        assertThrows(Exception.class, () -> first(single("m").replace("1.25", "bad")))
            .getMessage()
            .startsWith("Invalid number at line 7:"));
  }

  @Test
  void multipleRecords() throws Exception {
    String s = single("one") + single("two");
    var parser = new Mol2FileParser();
    try (var r = new StringReader(s)) {
      var pair = parser.loadGroup("x", r);
      assertEquals(2, pair.size());
      assertEquals(-1, r.read());
      assertEquals("one", first(s).getName());
      var out = new StringWriter();
      for (var m : pair) m.ensureHelperArrays(Molecule.cHelperRings);
      parser.save(pair, out);
      assertEquals(
          List.of("one", "two"),
          read(out.toString(), -1, -1).stream().map(Molecule3D::getName).toList());
    }
    assertTrue(parser.getErrors().isEmpty());
    assertTrue(parser.isOptimize3D());
    parser.setOptimize3D(false);
    assertFalse(parser.isOptimize3D());
  }

  @Test
  void formalCharges() throws Exception {
    String atoms = "10 N1 0 0 0 N.4\n2 H1 0 1 0 H\n3 H2 -1 0 0 H\n4 H3 1 0 0 H\n5 H4 0 -1 0 H\n";
    String bonds = "1 10 2 1\n2 10 3 1\n3 10 4 1\n4 10 5 1\n";
    var pair =
        read(
            record("N", atoms, bonds)
                + record(
                    "N",
                    atoms.substring(atoms.indexOf('\n') + 1)
                        + atoms.substring(0, atoms.indexOf('\n') + 1),
                    bonds),
            -1,
            -1);
    assertEquals(2, pair.size());
    for (var m : pair) {
      assertEquals(5, m.getAllAtoms());
      assertEquals(4, m.getAllBonds());
      assertEquals(7, m.getAtomicNo(0));
      assertEquals(1, m.getAtomCharge(0));
      assertEquals("N1", m.getAtomName(0));
      Set<String> names = new HashSet<>();
      for (int i = 1; i < 5; i++) {
        assertEquals(1, m.getAtomicNo(i));
        assertEquals(0, m.getAtomCharge(i));
        names.add(m.getAtomName(i));
      }
      assertEquals(Set.of("H1", "H2", "H3", "H4"), names);
    }
    var oxide = first(record("anion", "1 O 0 0 0 O.3\n2 C 1 0 0 C.3\n", "1 1 2 1\n"));
    assertEquals(-1, oxide.getAtomCharge(0));
  }

  @Test
  void auxiliaryFields() {
    var a = new Molecule3D();
    var b = new Molecule3D();
    a.getAuxiliaryInfos()
        .putAll(Map.of("count", "4", "mixed", "4", "label", "X", "optional", "5", "typed", 1));
    b.getAuxiliaryInfos()
        .putAll(Map.of("count", "-2", "mixed", "4.75", "label", "3", "typed", "2"));
    AbstractParser.convertDataToPrimitiveTypes(List.of());
    AbstractParser.convertDataToPrimitiveTypes(List.of(a, b));
    assertEquals(
        Map.of("count", 4, "mixed", 4., "label", "X", "optional", 5, "typed", 1),
        a.getAuxiliaryInfos());
    assertEquals(
        Map.of("count", -2, "mixed", 4.75, "label", "3", "typed", "2"), b.getAuxiliaryInfos());
  }

  @Test
  void compressedFiles() throws Exception {
    var p = new Mol2FileParser();
    for (String suffix : List.of(".mol2", ".mol2.gz", ".mol2.GZ")) {
      var path = dir.resolve("entry" + suffix);
      var m = first(single("label"));
      p.save(m, path.toString());
      assertEquals("label", p.load(path.toString()).getName());
      assertEquals("label", p.load(path.toFile()).getName());
      p.save(List.of(m, m), path.toString());
      assertEquals(2, p.loadGroup(path.toString()).size());
    }
    Path unnamed = Files.writeString(dir.resolve("empty.mol2"), single("") + single(""));
    assertEquals(
        List.of("empty.mol2#1", "empty.mol2#2"),
        p.loadGroup(unnamed.toString()).stream().map(Molecule3D::getName).toList());
  }

  @Test
  void zip() throws Exception {
    var p = new Mol2FileParser();
    var archive = dir.resolve("entry.mol2.zip");
    try (var zip = new ZipOutputStream(Files.newOutputStream(archive))) {
      zip.putNextEntry(new ZipEntry("folder/"));
      zip.closeEntry();
      zip.putNextEntry(new ZipEntry("folder/item.mol2"));
      zip.write(single("original").getBytes(StandardCharsets.UTF_8));
      zip.closeEntry();
    }
    if (PIN) {
      try {
        assertNull(p.load(archive.toFile()));
      } catch (NullPointerException e) {
        assertTrue(e.getStackTrace()[0].getClassName().endsWith("Mol2FileParser"));
      }
    } else assertEquals("original", p.load(archive.toFile()).getName());
    for (boolean many : List.of(false, true)) {
      var m = first(single("data"));
      if (PIN) {
        assertThrows(
            ZipException.class,
            () -> {
              if (many) p.save(List.of(m, m), archive.toString());
              else p.save(m, archive.toString());
            });
      } else {
        if (many) p.save(List.of(m, m), archive.toString());
        else p.save(m, archive.toString());
        try (var zip = new ZipFile(archive.toFile())) {
          assertEquals(1, zip.size());
          var entry = zip.getEntry("entry.mol2");
          assertNotNull(entry);
          try (var stream = zip.getInputStream(entry)) {
            assertTrue(
                new String(stream.readAllBytes(), StandardCharsets.UTF_8)
                    .startsWith(FIRST + "data"));
          }
        }
        assertEquals(many ? 2 : 1, p.loadGroup(archive.toString()).size());
      }
    }
  }

  public static class CharsetCheck {
    public static void main(String[] args) throws Exception {
      if (!java.nio.charset.Charset.defaultCharset().equals(StandardCharsets.US_ASCII))
        throw new AssertionError("Expected ASCII");
      var p = new Mol2FileParser();
      var m = new Molecule3D();
      m.addAtom(6);
      m.setName("\u03b1");
      for (String ext : List.of(".mol2", ".mol2.gz"))
        for (boolean many : List.of(false, true)) {
          Path path = Path.of(args[0], "test" + ext);
          if (many) p.save(List.of(m), path.toString());
          else p.save(m, path.toString());
          System.out.print(p.load(path.toFile()).getName().equals(m.getName()) ? "1" : "0");
        }
    }
  }

  @Test
  void encoding() throws Exception {
    var paths = new LinkedHashSet<String>();
    for (Class<?> t :
        List.of(Mol2EntryTest.class, Mol2FileParser.class, AbstractParser.class, Molecule3D.class))
      paths.add(Path.of(t.getProtectionDomain().getCodeSource().getLocation().toURI()).toString());
    var process =
        new ProcessBuilder(
                Path.of(System.getProperty("java.home"), "bin", "java").toString(),
                "-Dfile.encoding=US-ASCII",
                "-cp",
                String.join(File.pathSeparator, paths),
                CharsetCheck.class.getName(),
                dir.toString())
            .redirectError(ProcessBuilder.Redirect.INHERIT)
            .start();
    try {
      assertTrue(process.waitFor(20, TimeUnit.SECONDS));
      assertEquals(0, process.exitValue());
      try (var out = process.getInputStream()) {
        assertEquals(
            PIN ? "0000" : "1111", new String(out.readAllBytes(), StandardCharsets.US_ASCII));
      }
      var parser = new Mol2FileParser();
      assertEquals("α", parser.load(dir.resolve("test.mol2").toFile()).getName());
      assertEquals(PIN ? "?" : "α", parser.load(dir.resolve("test.mol2.gz").toFile()).getName());
    } finally {
      process.destroyForcibly();
    }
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
  void badGzip() throws Exception {
    var p = new Mol2FileParser();
    for (int i = 0; i < 5; i++) {
      var path = Files.writeString(dir.resolve("broken" + i + ".gz"), "broken");
      long start = collections();
      assertThrows(ZipException.class, () -> p.load(path.toFile()));
      if (!Files.isDirectory(Path.of("/proc/self/fd"))) return;
      boolean stillOpen = open(path);
      if (PIN && start != collections()) continue;
      assertEquals(PIN, stillOpen);
      return;
    }
    fail("No descriptor observation without intervening garbage collection");
  }
}
