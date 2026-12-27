import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.io.pdb.parser.*;
import com.actelion.research.util.IntArrayComparator;
import com.actelion.research.util.SortedList;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.text.ParseException;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.parallel.ResourceLock;
import org.junit.jupiter.api.parallel.Resources;

class PdbEntryTest {
  @TempDir Path dir;
  private static final boolean PIN = true;
  private static final String ATOM =
      "HETATM    1 NI    NI A   1       0.000   0.000   0.000  1.00 15.00          NI  ";
  private static final String HEADER =
      String.format(Locale.ROOT, "HEADER    %-40s%s   1ABC\n", "TEST ENTRY", "03-MAY-23");
  private static final String DB =
      "DBREF  1ABC A    1     5  PDB    1ABC     SAMPLE           1      5";
  private static final String FIRST = "DBREF1 1ABC B    1     9  UNIMES               SAMPLE";
  private static final String SECOND =
      "DBREF2 1ABC B     SAMPLE                               1           9";
  private static final String SPLIT = "SPLIT      1AAA 1BBB";
  private static final String CAVEAT = "CAVEAT     1ABC    CHECK INPUT";

  private static PDBFileEntry parse(String s) throws Exception {
    try (var r = new BufferedReader(new StringReader(s))) {
      return new PDBFileParser().parse(r);
    }
  }

  private static PDBFileEntry entry(String... lines) throws Exception {
    return parse((lines.length == 0 ? "" : String.join("\n", lines) + "\n") + ATOM + "\nEND\n");
  }

  @Test
  void caveat() throws Exception {
    for (boolean split : new boolean[] {false, true}) {
      var e = split ? entry(SPLIT, CAVEAT) : entry(CAVEAT);
      assertEquals(PIN ? "1ABC    CHECK INPUT" : split ? "1AAA 1BBB" : null, e.getSplit());
      assertEquals(PIN ? null : "1ABC    CHECK INPUT", e.getCaveat());
    }
  }

  @Test
  void splitControls() throws Exception {
    var e = entry(SPLIT);
    assertEquals("1AAA 1BBB", e.getSplit());
    assertNull(e.getCaveat());
    e.setCaveat("manual");
    e.setSplit("other");
    assertEquals("manual", e.getCaveat());
    assertEquals("other", e.getSplit());
  }

  @Test
  void extendedReferences() throws Exception {
    var e = entry(DB, FIRST, SECOND);
    assertEquals(PIN ? 3 : 1, e.getDBRef().size());
    assertEquals(DB.substring(7), e.getDBRef().get(0));
    assertEquals(PIN ? null : List.of(FIRST, SECOND), e.getDBRef1DBRef2());
    var only = entry(FIRST, SECOND, FIRST.replace(" B ", " C "), SECOND.replace(" B ", " C "));
    if (PIN) {
      assertEquals(4, only.getDBRef().size());
      assertNull(only.getDBRef1DBRef2());
    } else {
      assertNull(only.getDBRef());
      assertEquals(
          List.of(FIRST, SECOND, FIRST.replace(" B ", " C "), SECOND.replace(" B ", " C ")),
          only.getDBRef1DBRef2());
    }
  }

  @Test
  void referenceControls() throws Exception {
    var e = entry(DB, DB.replace(" A ", " C "));
    assertEquals(List.of(DB.substring(7), " 1ABC C 1 5 PDB 1ABC SAMPLE 1 5"), e.getDBRef());
    assertNull(e.getDBRef1DBRef2());
    e.setDBRef(List.of("short"));
    e.setDBRef1DBRef2(List.of("first", "second"));
    assertEquals(List.of("short"), e.getDBRef());
    assertEquals(List.of("first", "second"), e.getDBRef1DBRef2());
  }

  private static void date(Locale locale, boolean accepted) throws Exception {
    Locale old = Locale.getDefault(Locale.Category.FORMAT);
    try {
      Locale.setDefault(Locale.Category.FORMAT, locale);
      var e = parse(HEADER + ATOM + "\nEND\n");
      assertEquals("TEST ENTRY", e.getClassification());
      assertEquals(28, e.getAtomRecords().get(0).getAtomicNo());
      assertEquals(accepted ? "1ABC" : null, e.getID());
      assertEquals(
          accepted ? new GregorianCalendar(2023, Calendar.MAY, 3).getTime() : null,
          e.getDateDeposition());
    } finally {
      Locale.setDefault(Locale.Category.FORMAT, old);
    }
  }

  @Test
  @ResourceLock(Resources.LOCALE)
  void localizedHeader() throws Exception {
    date(Locale.FRANCE, !PIN);
    date(Locale.GERMANY, !PIN);
  }

  @Test
  @ResourceLock(Resources.LOCALE)
  void headerControls() throws Exception {
    date(Locale.US, true);
    var e = entry("HEADER    SHORT", "TITLE     HEADER TEST");
    assertEquals("SHORT", e.getClassification());
    assertNull(e.getDateDeposition());
    assertNull(e.getID());
    assertEquals("HEADER TEST", e.getTitle());
  }

  private static String matrix(int row, int serial) {
    return String.format(
        Locale.ROOT,
        "MTRIX%d %3d%10.6f%10.6f%10.6f     %10.5f    1",
        row,
        serial,
        row == 1 ? 1. : 0.,
        row == 2 ? 1. : 0.,
        row == 3 ? 1. : 0.,
        serial * 10.);
  }

  private static List<String> rows(PDBFileEntry e, int row) {
    return switch (row) {
      case 1 -> e.getMtrix1();
      case 2 -> e.getMtrix2();
      default -> e.getMtrix3();
    };
  }

  @Test
  void matrixTriplets() throws Exception {
    var e =
        entry(matrix(1, 1), matrix(2, 1), matrix(3, 1), matrix(1, 2), matrix(2, 2), matrix(3, 2));
    for (int i = 1; i <= 3; i++) {
      var list = rows(e, i);
      assertEquals(PIN ? 1 : 2, list.size());
      if (!PIN) assertEquals(matrix(i, 1).substring(6).trim(), list.get(0));
      assertEquals(matrix(i, 2).substring(6).trim(), list.get(list.size() - 1));
    }
  }

  @Test
  void matrixControls() throws Exception {
    var e =
        entry(
            "CRYST1 CELL",
            "ORIGX1    X",
            "ORIGX2    Y",
            "ORIGX3    Z",
            "SCALE1    A",
            "SCALE2    B",
            "SCALE3    C",
            matrix(1, 1),
            matrix(2, 1),
            matrix(3, 1));
    assertEquals(" CELL", e.getCryst1());
    assertEquals(List.of("X", "Y", "Z"), List.of(e.getOrigX1(), e.getOrigX2(), e.getOrigX3()));
    assertEquals(List.of("A", "B", "C"), List.of(e.getScale1(), e.getScale2(), e.getScale3()));
    for (int i = 1; i <= 3; i++)
      assertEquals(List.of(matrix(i, 1).substring(6).trim()), rows(e, i));
  }

  @Test
  void absentMaps() throws Exception {
    for (var e :
        List.of(new PDBFileEntry(), entry(), entry("REMARK   2 RESOLUTION.    1.85 ANGSTROMS."))) {
      assertNull(e.getHmId_Name());
      if (PIN) {
        assertThrows(NullPointerException.class, e::toString);
        assertThrows(NullPointerException.class, e::getRemarks);
        assertThrows(NullPointerException.class, e::getRemark2);
        assertThrows(NullPointerException.class, e::getNameIDs);
        assertThrows(NullPointerException.class, e::getSynonymIDs);
        assertThrows(NullPointerException.class, e::getFormulaIDs);
        assertThrows(NullPointerException.class, e::getSiteIDs);
        assertThrows(NullPointerException.class, () -> e.getSite("X"));
      } else {
        assertTrue(e.toString().contains("classification="));
        assertTrue(e.getRemarks().isEmpty());
        assertNull(e.getRemark0());
        assertNull(e.getRemark1());
        assertNull(e.getRemark2());
        assertNull(e.getRemark3());
        assertTrue(e.getNameIDs().isEmpty());
        assertTrue(e.getSynonymIDs().isEmpty());
        assertTrue(e.getFormulaIDs().isEmpty());
        assertTrue(e.getSiteIDs().isEmpty());
        assertNull(e.getName("X"));
        assertNull(e.getSynonyms("X"));
        assertNull(e.getFormula("X"));
        assertNull(e.getSite("X"));
      }
    }
  }

  @Test
  void populatedMaps() {
    var e = new PDBFileEntry();
    var remarks = new HashMap<>(Map.of(0, "zero", 1, "one", 2, "two", 3, "three", 400, "other"));
    e.setRemarks(remarks);
    assertEquals(List.of(0, 1, 2, 3, 400), e.getRemarks());
    assertEquals(
        List.of("zero", "one", "two", "three"),
        List.of(e.getRemark0(), e.getRemark1(), e.getRemark2(), e.getRemark3()));
    assertEquals("other", e.getRemark(400));
    assertNull(e.getRemark(9));
    assertTrue(e.toString().contains("remark400='other'"));
    var map = new HashMap<>(Map.of("ZZZ", "last", "AAA", "first"));
    e.setHmId_Name(map);
    e.setHmId_Synonyms(map);
    e.setHmId_Formula(map);
    e.setHmId_Site(map);
    assertSame(map, e.getHmId_Name());
    for (var ids : List.of(e.getNameIDs(), e.getSynonymIDs(), e.getFormulaIDs(), e.getSiteIDs())) {
      assertEquals(List.of("AAA", "ZZZ"), ids);
      ids.clear();
      assertEquals(2, map.size());
    }
    assertEquals("first", e.getName("AAA"));
    assertEquals("last", e.getSynonyms("ZZZ"));
    assertEquals("first", e.getFormula("AAA"));
    assertEquals("last", e.getSite("ZZZ"));
    assertNull(e.getSite("NONE"));
  }

  private static final class Capture extends PDBFileParser {
    BufferedReader supplied;

    @Override
    public PDBFileEntry parse(BufferedReader reader) throws IOException, ParseException {
      supplied = reader;
      return super.parse(reader);
    }
  }

  @Test
  void ownedStreams() throws Exception {
    for (boolean gzip : new boolean[] {false, true})
      for (boolean valid : new boolean[] {false, true}) {
        var file = dir.resolve((valid ? "good" : "bad") + (gzip ? ".pdb.gz" : ".pdb"));
        try (OutputStream stream =
            gzip
                ? new GZIPOutputStream(Files.newOutputStream(file))
                : Files.newOutputStream(file)) {
          String content = (valid ? ATOM : ATOM.replace("   0.000", " invalid")) + "\nEND\n";
          stream.write(content.getBytes(StandardCharsets.UTF_8));
        }
        var parser = new Capture();
        try {
          if (valid)
            assertEquals(28, parser.parse(file.toFile()).getAtomRecords().get(0).getAtomicNo());
          else assertThrows(NumberFormatException.class, () -> parser.parse(file.toFile()));
          assertNotNull(parser.supplied);
          if (PIN) assertEquals(-1, parser.supplied.read());
          else assertThrows(IOException.class, () -> parser.supplied.read());
        } finally {
          if (parser.supplied != null) parser.supplied.close();
        }
      }
  }

  @Test
  void suppliedReader() throws Exception {
    try (var r = new BufferedReader(new StringReader(ATOM + "\r\nEND\r\n"))) {
      assertTrue(new PDBFileParser().parse(r).isEnd());
      assertEquals(-1, r.read());
    }
  }

  @Test
  void sections() throws Exception {
    var e =
        entry(
            "OBSLTE    OLD",
            "TITLE     PART ONE",
            "TITLE    2 PART TWO",
            "COMPND    TYPE",
            "SOURCE    LOCAL",
            "KEYWDS    SAMPLE",
            "EXPDTA    X-RAY DIFFRACTION",
            "NUMMDL    1",
            "MDLTYP    MINIMIZED",
            "AUTHOR    SAMPLE",
            "REVDAT   REVISION",
            "SPRSDE    PRIOR",
            "JRNL      JOURNAL",
            "REMARK   2 RESOLUTION.    1.85 ANGSTROMS.",
            "SEQADV    SEQUENCE",
            "SEQRES   1 A    2  GLY ALA",
            "SEQRES   1 B    1  MET",
            "MODRES    MODIFIED",
            "HET       LIGAND",
            "HELIX     H1",
            "SHEET     S1",
            "SSBOND    SS1",
            "LINK      L1",
            "CISPEP    P1");
    assertEquals("OLD", e.getObsolete());
    assertEquals("PART ONE PART TWO", e.getTitle());
    assertEquals("TYPE", e.getCompound());
    assertEquals("LOCAL", e.getSource());
    assertEquals("SAMPLE", e.getKeywords());
    assertEquals("X-RAY DIFFRACTION", e.getExpdata());
    assertEquals("1", e.getNummdl());
    assertEquals("MINIMIZED", e.getMdltyp());
    assertEquals("SAMPLE", e.getAuthor());
    assertEquals(List.of("REVISION"), e.getRevdat());
    assertEquals("PRIOR", e.getSprsde());
    assertEquals(List.of("JOURNAL"), e.getJrnl());
    assertEquals("1.85", e.getResolution());
    assertEquals(List.of("SEQUENCE"), e.getSEQADV());
    assertEquals(List.of("GLY ALA", "MET"), e.getSEQRES());
    assertEquals(List.of("MODIFIED"), e.getModRes());
    assertEquals(List.of("LIGAND"), e.getHet());
    assertEquals(List.of("H1"), e.getHelix());
    assertEquals(List.of("S1"), e.getSheet());
    assertEquals(List.of("SS1"), e.getSSBond());
    assertEquals(List.of("L1"), e.getLink());
    assertEquals(List.of("P1"), e.getCisPep());
  }

  @Test
  void continuedFields() throws Exception {
    var e =
        entry(
            "HETNAM     ZZZ THIRD",
            "HETNAM   2 ZZZ PART",
            "HETNAM     AAA FIRST",
            "HETSYN     ZZZ ALIAS",
            "HETSYN   2 ZZZ MORE",
            "HETSYN     AAA ONE",
            "FORMUL   1  ZZZ    C2",
            "FORMUL   1  ZZZ  2 H6",
            "FORMUL   2  AAA    H2 O",
            "SITE     1 ZZZ  2 GLY A   1",
            "SITE     2 ZZZ  2 ALA A   2",
            "SITE     1 AAA  1 MET A   3");
    for (var ids : List.of(e.getNameIDs(), e.getSynonymIDs(), e.getFormulaIDs(), e.getSiteIDs()))
      assertEquals(List.of("AAA", "ZZZ"), ids);
    assertEquals("THIRD PART", e.getName("ZZZ"));
    assertEquals("FIRST", e.getName("AAA"));
    assertEquals("ALIAS MORE", e.getSynonyms("ZZZ"));
    assertEquals("ONE", e.getSynonyms("AAA"));
    assertEquals("C2 H6", e.getFormula("ZZZ"));
    assertEquals("H2 O", e.getFormula("AAA"));
    assertEquals("GLY A   1 ALA A   2", e.getSite("ZZZ"));
    assertEquals("MET A   3", e.getSite("AAA"));
  }

  private static String atom(int serial, String insertion, double x) {
    return String.format(
        Locale.ROOT,
        "ATOM  %5d  CA  UNK A%4d%1s   %8.3f%8.3f%8.3f%6.2f%6.2f           C  ",
        serial,
        -2,
        insertion,
        x,
        1.5,
        -2.,
        .25,
        14.);
  }

  @Test
  void serialAndInsertion() throws Exception {
    var e = entry(atom(90001, "B", 2), atom(90000, "A", 1), "TER");
    var records = e.getAtomRecords();
    assertEquals(3, records.size());
    var a = records.get(1);
    var b = records.get(2);
    assertEquals(90000, a.getSerialId());
    assertEquals(90001, b.getSerialId());
    assertEquals("A", a.getInsertionCode());
    assertEquals("B", b.getInsertionCode());
    assertNotEquals(a.getGroupName(), b.getGroupName());
    assertEquals(-2, a.getAuthSeqID());
    assertEquals(-2, a.getLabelSeqID());
    assertTrue(a.isTerminalC());
    assertFalse(b.isTerminalC());
    assertEquals(.25, a.getOccupancy());
    assertEquals(1., a.getX());
    assertEquals(-1.5, a.getY());
    assertEquals(2., a.getZ());
    var snapshot = a.getAtomCoordinates();
    snapshot.x = 444;
    assertEquals(1., a.getX());
    assertEquals(6, a.getAtomicNo());
    assertEquals("CA", a.getLabelAtomName());
    assertEquals("UNK", a.getResName());
    assertEquals("A", a.getChainID());
    assertFalse(a.isHetAtom());
    assertTrue(records.get(0).isHetAtom());
    assertEquals("", a.getLabelAltID());
    assertTrue(a.compareTo(b) < 0);
  }

  @Test
  void modelBoundaries() throws Exception {
    String first = atom(11, "", 3), second = atom(11, "", 7);
    var lines =
        List.of(
            "NUMMDL    2",
            "MODEL        1",
            first,
            "ENDMDL",
            "MODEL        2",
            second,
            "ENDMDL",
            "MASTER    1234",
            "END");
    var e = parse(String.join("\n", lines) + "\n");
    assertEquals("2", e.getNummdl());
    assertEquals("1", e.getModel().trim());
    assertEquals("1234", e.getMaster());
    assertTrue(e.isEnd());
    assertEquals(1, e.getAtomRecords().size());
    assertEquals(3., e.getAtomRecords().get(0).getX());
    var parser = new ModelParser();
    var out = new TreeSet<AtomRecord>();
    parser.parse(lines, 1, out);
    assertEquals(7, parser.getIndexLine());
    assertEquals(1, out.size());
    assertTrue(out.first().isTerminalC());
    var distinct =
        List.of(
            "MODEL        1", first, "ENDMDL", "MODEL        2", atom(12, "", 7), "ENDMDL", "END");
    out.clear();
    parser.parse(distinct, 0, out);
    assertEquals(2, out.size());
    assertEquals(6, parser.getIndexLine());
    assertEquals(7., out.last().getX());
  }

  @Test
  void atomMetadata() throws Exception {
    var r =
        entry(
                atom(10, "", 0),
                "ANISOU   10  CA  UNK A  -2      117    245    415     -7     -1      8       C  ")
            .getAtomRecords()
            .get(1);
    assertNull(r.getAnisou());
    r.setAnisou("manual");
    assertEquals("manual", r.getAnisou());
    var other = new AtomRecord();
    other.setAtomAndCompName("OX", "MOD");
    assertEquals("OX", other.getLabelAtomName());
    assertEquals("MOD", other.getResName());
    assertEquals("A", other.getChainID());
    r.setCovalentBridgeAtom(other);
    assertSame(other, r.getCovalentBridgeAtom());
    r.setTerminalC(true);
    assertTrue(r.isTerminalC());
    var shortLine = atom(2, "", 0).substring(0, 54);
    var truncated = entry(shortLine).getAtomRecords().get(1);
    assertEquals(1., truncated.getOccupancy());
    assertEquals(6, truncated.getAtomicNo());
  }

  @Test
  void mutableEntry() throws Exception {
    var e = new PDBFileEntry();
    e.setClassification("TEST");
    e.setID("1XYZ");
    e.setTitle("TITLE");
    var date = new Date(1234L);
    e.setDateDeposition(date);
    assertSame(date, e.getDateDeposition());
    assertEquals("TEST", e.getClassification());
    assertEquals("TITLE", e.getTitle());
    var records = entry(atom(2, "", 1)).getAtomRecords();
    e.setAtoms(records);
    assertSame(records, e.getAtomRecords());
    e.setTemplateConnections(new SortedList<>(new IntArrayComparator()));
    e.setNonStandardConnections(new ArrayList<>());
    var g = e.extractMols();
    assertEquals("1XYZ", g.get("protein").get(0).getName());
    assertEquals(1, g.get("ligand").size());
    e.setModel(" M1 ");
    assertEquals(" M1 ", e.getModel());
    e.setMaster("M");
    assertEquals("M", e.getMaster());
    e.setEnd(true);
    assertTrue(e.isEnd());
  }

  @Test
  void independentFieldUpdates() {
    var e = new PDBFileEntry();
    e.setObsolete("Obsolete");
    e.setCompound("Compound");
    e.setSource("Source");
    e.setKeywords("Keywords");
    e.setExpdata("Expdata");
    e.setNummdl("Nummdl");
    e.setMdltyp("Mdltyp");
    e.setAuthor("Author");
    e.setSprsde("Sprsde");
    e.setResolution("Resolution");
    e.setCryst1("Cryst1");
    e.setOrigX1("OrigX1");
    e.setOrigX2("OrigX2");
    e.setOrigX3("OrigX3");
    e.setScale1("Scale1");
    e.setScale2("Scale2");
    e.setScale3("Scale3");
    e.setRevdat(List.of("Revdat"));
    e.setJrnl(List.of("Jrnl"));
    e.setSEQADV(List.of("SEQADV"));
    e.setSEQRES(List.of("SEQRES"));
    e.setModRes(List.of("ModRes"));
    e.setHet(List.of("Het"));
    e.setHelix(List.of("Helix"));
    e.setSheet(List.of("Sheet"));
    e.setSSBond(List.of("SSBond"));
    e.setLink(List.of("Link"));
    e.setCisPep(List.of("CisPep"));
    e.setMtrix1(List.of("Mtrix1"));
    e.setMtrix2(List.of("Mtrix2"));
    e.setMtrix3(List.of("Mtrix3"));
    assertEquals("Obsolete", e.getObsolete());
    assertEquals("Compound", e.getCompound());
    assertEquals("Source", e.getSource());
    assertEquals("Keywords", e.getKeywords());
    assertEquals("Expdata", e.getExpdata());
    assertEquals("Nummdl", e.getNummdl());
    assertEquals("Mdltyp", e.getMdltyp());
    assertEquals("Author", e.getAuthor());
    assertEquals("Sprsde", e.getSprsde());
    assertEquals("Resolution", e.getResolution());
    assertEquals("Cryst1", e.getCryst1());
    assertEquals("OrigX1", e.getOrigX1());
    assertEquals("OrigX2", e.getOrigX2());
    assertEquals("OrigX3", e.getOrigX3());
    assertEquals("Scale1", e.getScale1());
    assertEquals("Scale2", e.getScale2());
    assertEquals("Scale3", e.getScale3());
    assertEquals(List.of("Revdat"), e.getRevdat());
    assertEquals(List.of("Jrnl"), e.getJrnl());
    assertEquals(List.of("SEQADV"), e.getSEQADV());
    assertEquals(List.of("SEQRES"), e.getSEQRES());
    assertEquals(List.of("ModRes"), e.getModRes());
    assertEquals(List.of("Het"), e.getHet());
    assertEquals(List.of("Helix"), e.getHelix());
    assertEquals(List.of("Sheet"), e.getSheet());
    assertEquals(List.of("SSBond"), e.getSSBond());
    assertEquals(List.of("Link"), e.getLink());
    assertEquals(List.of("CisPep"), e.getCisPep());
    assertEquals(List.of("Mtrix1"), e.getMtrix1());
    assertEquals(List.of("Mtrix2"), e.getMtrix2());
    assertEquals(List.of("Mtrix3"), e.getMtrix3());
  }
}
