import static com.actelion.research.chem.io.pdb.parser.StructureAssembler.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule3D;
import com.actelion.research.chem.io.pdb.mmcif.*;
import com.actelion.research.chem.io.pdb.parser.*;
import java.io.*;
import java.lang.management.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MmcifEntryTest {
  private static final boolean PIN = true;
  @TempDir Path dir;
  private static final String FIELDS =
      "group_PDB id label_atom_id label_alt_id label_seq_id auth_comp_id auth_asym_id auth_seq_id"
          + " pdbx_PDB_ins_code Cartn_x Cartn_y Cartn_z occupancy B_iso_or_equiv type_symbol";
  private static final String ATOM = "ATOM 1 C . 1 UNK A 1 ? -20 0 0 1 10 C";
  private static final String TEMPL =
      "loop_\n"
          + "_chem_comp_bond.comp_id\n"
          + "_chem_comp_bond.atom_id_1\n"
          + "_chem_comp_bond.atom_id_2\n"
          + "LIG C1 O1\n"
          + "#\n";

  private static BufferedReader reader(String s) {
    return new BufferedReader(new StringReader(s));
  }

  private static PDBFileEntry read(String s) throws IOException {
    try (var r = reader(s)) {
      return MMCIFParser.parse(r);
    }
  }

  private static String loop(String fields, String... rows) {
    var b = new StringBuilder("loop_\n");
    for (String key : fields.split(" ")) b.append("_atom_site.").append(key).append('\n');
    return b + String.join("\n", rows) + "\n#\n";
  }

  private static String ligand(int id, String symbol, int seq, String code, double x) {
    return "HETATM "
        + id
        + " "
        + symbol
        + "1 . . LIG A "
        + seq
        + " "
        + code
        + " "
        + x
        + " 0 0 1 10 "
        + symbol;
  }

  private static List<Molecule3D> ligands(String input) throws Exception {
    var e = read("data_X\n#\n" + input);
    var groups = e.extractMols();
    assertEquals(1, groups.get(PROTEIN_GROUP).get(0).getAllAtoms());
    return groups.get(LIGAND_GROUP);
  }

  private static int bonds(int seq, boolean template) throws Exception {
    // A stretched synthetic pair separates a recorded edge from geometry fallback.
    String records = loop(FIELDS, ATOM, ligand(2, "C", seq, "?", 0), ligand(3, "O", seq, "?", 2.4));
    var result = ligands(records + (template ? TEMPL : ""));
    assertEquals(1, result.size());
    var m = result.get(0);
    assertEquals(2, m.getAllAtoms());
    if (m.getAllBonds() == 1) assertEquals(1, m.getBondOrder(0));
    return m.getAllBonds();
  }

  @Test
  void templateIdentity() throws Exception {
    for (int seq : new int[] {-10, -1, 0}) assertEquals(PIN ? 0 : 1, bonds(seq, true));
    for (boolean reverse : new boolean[] {false, true}) {
      var rows =
          List.of(
              ATOM,
              ligand(2, "C", 1, "A", 0),
              ligand(3, "O", 1, "B", 7.43),
              ligand(4, "O", 1, "A", 1.43),
              ligand(5, "C", 1, "B", 6));
      var order = new ArrayList<>(rows);
      if (reverse) Collections.reverse(order);
      var groups = ligands(loop(FIELDS, order.toArray(String[]::new)) + TEMPL);
      assertEquals(PIN ? 1 : 2, groups.size());
      Set<Set<Integer>> ids = new HashSet<>();
      int count = 0;
      for (var m : groups) {
        Set<Integer> members = new TreeSet<>();
        for (int i = 0; i < m.getAllAtoms(); i++) members.add(m.getAtomSequence(i));
        ids.add(members);
        count += m.getAllBonds();
      }
      assertEquals(2, count);
      assertEquals(PIN ? Set.of(Set.of(2, 3, 4, 5)) : Set.of(Set.of(2, 4), Set.of(3, 5)), ids);
    }
  }

  @Test
  void templateControls() throws Exception {
    for (int seq : new int[] {1, 10, 300}) assertEquals(1, bonds(seq, true));
    for (int seq : new int[] {-1, 0, 1}) assertEquals(0, bonds(seq, false));
    var different =
        ligands(
            loop(FIELDS, ATOM, ligand(2, "C", 1, "?", 0), ligand(3, "O", 2, "?", 1.43)) + TEMPL);
    assertEquals(2, different.size());
    for (var m : different) assertEquals(0, m.getAllBonds());
    assertEquals("C1_0_LIG_0_.", MMCIFParser.atomDescription("C1", ".", "LIG", "?", "."));
    assertEquals("O1_2_._-3_Z", MMCIFParser.atomDescription("O1", "2", "?", "-3", "Z"));
  }

  @Test
  void nonstandardLinks() throws Exception {
    String records = loop(FIELDS, ATOM, ligand(2, "C", 1, "?", 0), ligand(3, "O", 2, "?", 1.43));
    assertEquals(2, ligands(records).size());
    StringBuilder fields = new StringBuilder("loop_\n_struct_conn.conn_type_id\n");
    for (int p = 1; p <= 2; p++)
      for (String k :
          List.of("label_atom_id", "label_seq_id", "auth_comp_id", "auth_seq_id", "auth_asym_id"))
        fields.append("_struct_conn.ptnr").append(p).append('_').append(k).append('\n');
    for (String pair : List.of("C1 . LIG 1 A O1 . LIG 2 A", "O1 . LIG 2 A C1 . LIG 1 A")) {
      var groups = ligands(records + fields + "covale " + pair + "\n#\n");
      assertEquals(1, groups.size());
      assertEquals(2, groups.get(0).getAllAtoms());
      assertEquals(1, groups.get(0).getAllBonds());
      assertEquals(1, groups.get(0).getBondOrder(0));
    }
  }

  @Test
  void firstItem() throws Exception {
    assertEquals(PIN ? null : "TEST", read("data_X\n_entry.id TEST\n#\n").getID());
    String data = "data_X\n" + loop(FIELDS, ATOM);
    if (PIN) assertThrows(IOException.class, () -> read(data));
    else assertEquals(1, read(data).getAtomRecords().size());
  }

  @Test
  void headerControls() throws Exception {
    String s =
        "data_X\n"
            + "#\n"
            + "_entry.id TEST\n"
            + "#\n"
            + "_citation.title 'A small example'\n"
            + "#\n"
            + "_struct_keywords.text \"Case Sensitive\"\n"
            + "#\n"
            + "_refine.ls_d_res_high 1.65\n"
            + "#\n";
    for (String input : List.of(s, s.replace("\n", "\r\n"))) {
      var e = read(input);
      assertEquals("TEST", e.getID());
      assertEquals("A small example", e.getTitle());
      assertEquals("Case Sensitive", e.getKeywords());
      assertEquals("1.65", e.getResolution());
    }
  }

  @Test
  void missingDate() throws Exception {
    String s = "_pdbx_database_status.status_code REL\n#\n_entry.id TEST\n#\n";
    if (PIN) assertThrows(NullPointerException.class, () -> read(s));
    else {
      var e = read(s);
      assertNull(e.getDateDeposition());
      assertEquals("TEST", e.getID());
    }
  }

  @Test
  void dateControls() throws Exception {
    String prefix = "_pdbx_database_status.recvd_initial_deposition_date ";
    assertEquals(
        new GregorianCalendar(2024, Calendar.FEBRUARY, 29).getTime(),
        read(prefix + "2024-02-29\n#\n").getDateDeposition());
    for (String v : List.of(".", "?", "invalid"))
      assertNull(read(prefix + v + "\n#\n").getDateDeposition());
  }

  @Test
  void tokens() throws Exception {
    String s = "_citation.title\n;first\n  second\n\nthird\n;\n#\n";
    assertEquals(PIN ? "firstsecondthird" : "first\n  second\n\nthird", read(s).getTitle());
    assertEquals(
        PIN ? "first" : "first\n#\nsecond",
        read("_citation.title\n;first\n#\nsecond\n;\n#\n").getTitle());
    for (String q : List.of("'", "\"")) {
      String content = "a" + q + "b";
      String text = "_citation.title " + q + content + q + "\n#\n";
      if (PIN) assertThrows(IOException.class, () -> read(text));
      else assertEquals(content, read(text).getTitle());
    }
    String tabs = "_entry.id\tTEST\n#\n",
        blank = "_entry.id TEST\n\n#\n",
        eof = "_entry.id TEST\n",
        comment = "_entry.id TEST # comment\n#\n";
    if (PIN) {
      assertThrows(IOException.class, () -> read(tabs));
      assertThrows(StringIndexOutOfBoundsException.class, () -> read(blank));
      assertThrows(NullPointerException.class, () -> read(eof));
      assertThrows(IOException.class, () -> read(comment));
    } else
      for (String v : List.of(tabs, blank, eof, comment)) assertEquals("TEST", read(v).getID());
    try (var r = reader("_other.key\nignored\n#\nnext\n")) {
      var t = new MMCIFTable(r);
      t.skip(r);
      assertEquals(!PIN, t.isDone());
      assertEquals("next", r.readLine());
    }
  }

  @Test
  void tokenControls() throws Exception {
    try (var r =
        reader(
            "_example.id\n"
                + "_example.value\n"
                + "1 'two words' 2\n"
                + "\"more words\"\n"
                + "3\n"
                + ";single line\n"
                + ";\n"
                + "#\n")) {
      var t = new MMCIFTable(r);
      assertEquals("_example", t.getName());
      assertArrayEquals(new String[] {"id", "value"}, t.getHeaderNames());
      assertEquals(0, t.getIndex("id"));
      assertEquals(-1, t.getIndex("missing"));
      assertArrayEquals(new String[] {"1", "two words"}, t.parseRow(r));
      assertArrayEquals(new String[] {"2", "more words"}, t.parseRow(r));
      assertArrayEquals(new String[] {"3", "single line"}, t.parseRow(r));
      assertNull(t.parseRow(r));
      assertTrue(t.isDone());
    }
    for (String s : List.of("_bad\n1\n#\n", "_a.x.y\n1\n#\n", "_a.x\n_b.y\n1 2\n#\n"))
      try (var r = reader(s)) {
        assertThrows(IOException.class, () -> new MMCIFTable(r));
      }
    try (var r = reader("_a.x\n_a.y\n1\n#\n")) {
      var t = new MMCIFTable(r);
      assertThrows(IOException.class, () -> t.parseRow(r));
    }
    try (var r = reader("#\n")) {
      assertThrows(IOException.class, () -> new MMCIFBlock("_entry.id", r));
    }
  }

  @Test
  void nameCase() throws Exception {
    assertEquals(PIN ? null : "AbCd", read("_ENTRY.ID AbCd\n#\n").getID());
    try (var r = reader("#\n")) {
      var block = new MMCIFBlock("_Entry.Id AbCd", r);
      assertEquals(!PIN, block.is("entry"));
      assertEquals(PIN ? null : "AbCd", block.get("id"));
    }
    try (var r = reader("_sample.FiElD\nvalue\n#\n")) {
      var table = new MMCIFTable(r);
      assertEquals(PIN ? -1 : 0, table.getIndex("field"));
      assertArrayEquals(new String[] {"FiElD"}, table.getHeaderNames());
    }
    for (String input :
        List.of(
            loop(FIELDS, ATOM).replace("_atom_site.", "_ATOM_SITE."),
            loop(FIELDS, ATOM).replace("loop_", "LOOP_").replace("_atom_site.", "_ATOM_SITE."))) {
      if (PIN && input.startsWith("LOOP_")) assertThrows(IOException.class, () -> read(input));
      else {
        var e = read(input);
        if (PIN) assertNull(e.getAtomRecords());
        else assertEquals(6, e.getAtomRecords().get(0).getAtomicNo());
      }
    }
  }

  @Test
  void nameControls() throws Exception {
    try (var r = reader("_entry.other xyz\n#\n")) {
      var b = new MMCIFBlock("_entry.id AxYz", r);
      assertTrue(b.is("entry"));
      assertFalse(b.is("other"));
      assertEquals("AxYz", b.get("id"));
      assertEquals("xyz", b.get("other"));
      assertNull(b.get("missing"));
    }
    var e = read(loop(FIELDS, ATOM));
    assertEquals("UNK", e.getAtomRecords().get(0).getResName());
  }

  @Test
  void optionalColumns() throws Exception {
    var fields = new ArrayList<>(List.of(FIELDS.split(" ")));
    var row = new ArrayList<>(List.of(ATOM.split(" ")));
    for (String field : List.of("pdbx_PDB_ins_code", "occupancy", "B_iso_or_equiv")) {
      int pos = fields.indexOf(field);
      var f = new ArrayList<>(fields);
      f.remove(pos);
      var r = new ArrayList<>(row);
      r.remove(pos);
      String text = loop(String.join(" ", f), String.join(" ", r));
      if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> read(text));
      else {
        var atom = read(text).getAtomRecords().get(0);
        assertEquals(1., atom.getOccupancy());
        assertEquals(field.equals("pdbx_PDB_ins_code") ? "." : "?", atom.getInsertionCode());
      }
    }
    for (String field : List.of("label_seq_id", "auth_seq_id")) {
      var r = new ArrayList<>(row);
      r.set(fields.indexOf(field), "?");
      var text = loop(FIELDS, String.join(" ", r));
      if (PIN) assertThrows(NumberFormatException.class, () -> read(text));
      else {
        var atom = read(text).getAtomRecords().get(0);
        assertEquals(field.equals("label_seq_id") ? 0 : 1, atom.getLabelSeqID());
        assertEquals(field.equals("auth_seq_id") ? 0 : 1, atom.getAuthSeqID());
      }
    }
  }

  @Test
  void atomFields() throws Exception {
    String row = "HETATM 99999 O2 B 8 LIG X -2 A 1.25 -2.5 3.75 0.65 11 O";
    for (boolean reverse : new boolean[] {false, true}) {
      var keys =
          new ArrayList<>(List.of(FIELDS.replace("auth_comp_id", "label_comp_id").split(" ")));
      var values = new ArrayList<>(List.of(row.split(" ")));
      if (reverse) {
        Collections.reverse(keys);
        Collections.reverse(values);
      }
      var a = read(loop(String.join(" ", keys), String.join(" ", values))).getAtomRecords().get(0);
      assertTrue(a.isHetAtom());
      assertEquals(99999, a.getSerialId());
      assertEquals("O2", a.getLabelAtomName());
      assertEquals("B", a.getLabelAltID());
      assertEquals(8, a.getLabelSeqID());
      assertEquals(-2, a.getAuthSeqID());
      assertEquals("LIG", a.getResName());
      assertEquals("X", a.getChainID());
      assertEquals("A", a.getInsertionCode());
      assertEquals(8, a.getAtomicNo());
      assertEquals(.65, a.getOccupancy());
      assertEquals(1.25, a.getX());
      assertEquals(-2.5, a.getY());
      assertEquals(3.75, a.getZ());
    }
    assertThrows(
        NumberFormatException.class, () -> read(loop(FIELDS, row.replace("-2.5", "invalid"))));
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

  private Path write(String suffix, boolean gzip, String content) throws IOException {
    Path path = dir.resolve("input" + suffix);
    try (var out =
        gzip ? new GZIPOutputStream(Files.newOutputStream(path)) : Files.newOutputStream(path)) {
      out.write(content.getBytes(StandardCharsets.UTF_8));
    }
    return path;
  }

  private static long collections() {
    return ManagementFactory.getGarbageCollectorMXBeans().stream()
        .mapToLong(GarbageCollectorMXBean::getCollectionCount)
        .sum();
  }

  @Test
  void ownedFile() throws Exception {
    for (int i = 0; i < 5; i++) {
      var path = write(i + ".cif", false, "_entry.id LIST\n#\n");
      var gzip = write(i + ".mmcif.gz", true, "_entry.id INVALID\n#\nloop_\n_bad\n#\n");
      long start = collections();
      assertEquals("LIST", MMCIFParser.parse(path.toFile()).getID());
      assertThrows(IOException.class, () -> MMCIFParser.parse(gzip.toString()));
      if (!Files.isDirectory(Path.of("/proc/self/fd"))) return;
      boolean plainOpen = open(path), gzipOpen = open(gzip);
      // A collection may close a leaked descriptor before observation. Retry with fresh paths.
      if (PIN && start != collections()) continue;
      assertEquals(PIN, plainOpen);
      assertEquals(PIN, gzipOpen);
      return;
    }
    fail("No descriptor observation without intervening garbage collection");
  }

  @Test
  void streamControls() throws Exception {
    String data = "data_TEST\n#\n_entry.id TEST\n#\n";
    for (String suffix : List.of(".cif", ".mmcif", ".cif.gz", ".mmcif.gz")) {
      var path = write(suffix, suffix.endsWith(".gz"), data);
      assertEquals("TEST", MMCIFParser.parse(path.toFile()).getID());
      assertEquals("TEST", MMCIFParser.parse(path.toString()).getID());
    }
    try (var supplied = reader(data)) {
      assertEquals("TEST", MMCIFParser.parse(supplied).getID());
      assertEquals(-1, supplied.read());
    }
  }
}
