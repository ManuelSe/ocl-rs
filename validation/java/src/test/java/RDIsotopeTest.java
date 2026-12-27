import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.io.*;
import com.actelion.research.chem.reaction.Reaction;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RDIsotopeTest {
  @TempDir Path dir;
  private static final boolean PIN = true;
  private static final String HEADER = "$RDFILE 1\n$DATM 12/27/26 00:00\n";
  private static final String[] SYMBOL = {"C", "Cl", "F", "H"};
  private static final int[] Z = {6, 17, 9, 1},
      MAP = {17, 51, 3, 29},
      X = {0, -1, -1, 1},
      Y = {0, 1, -1, 0};

  private static int[] order(int code, int size) {
    var pool = new ArrayList<Integer>();
    for (int i = 0; i < size; i++) pool.add(i);
    int[] result = new int[size];
    for (int i = 0; i < size; i++) {
      result[i] = pool.remove(code % (size - i));
      code /= size - i;
    }
    return result;
  }

  private static String table(boolean v3, int permutation, boolean solid, int mass) {
    var text =
        new StringBuilder(
            v3
                ? "M  V30 BEGIN CTAB\nM  V30 COUNTS 4 3 0 0 0\nM  V30 BEGIN ATOM\n"
                : "isotope\n  OCL-RS\n\n  4  3  0  0  1  0  0  0  0  0999 V2000\n");
    int[] id = new int[4];
    int n = 0;
    for (int atom : order(permutation % 24, 4)) {
      id[atom] = ++n;
      if (v3) {
        text.append(
            "M  V30 "
                + n
                + " "
                + SYMBOL[atom]
                + " "
                + X[atom]
                + " "
                + Y[atom]
                + " 0 "
                + MAP[atom]
                + (atom == 3 && mass != 0 ? " MASS=" + mass : "")
                + "\n");
      } else {
        text.append(
            String.format(
                Locale.ROOT,
                "%10.4f%10.4f%10.4f %-3s 0  0  0  0  0  0  0  0  0%3d  0  0\n",
                (double) X[atom],
                (double) Y[atom],
                0.,
                SYMBOL[atom],
                MAP[atom]));
      }
    }
    if (v3) text.append("M  V30 END ATOM\nM  V30 BEGIN BOND\n");
    int e = 0;
    for (int index : order(permutation / 24, 3)) {
      int end = id[index + 1];
      if (v3)
        text.append(
            "M  V30 "
                + (++e)
                + " 1 "
                + id[0]
                + " "
                + end
                + (index == 0 ? " CFG=" + (solid ? 1 : 3) : "")
                + "\n");
      else
        text.append(
            "  "
                + id[0]
                + "  "
                + end
                + "  1  "
                + (index == 0 ? (solid ? 1 : 6) : 0)
                + "  0  0  0\n");
    }
    if (v3)
      return text
          + "M  V30 END BOND\nM  V30 BEGIN COLLECTION\nM  V30 MDLV30/STEABS ATOMS=(1 "
          + id[0]
          + ")\nM  V30 END COLLECTION\nM  V30 END CTAB\n";
    if (mass != 0) text.append("M  ISO  1   " + id[3] + "   " + mass + "\n");
    return text + "M  END\n";
  }

  private static String reaction(boolean v3, int order, boolean before, boolean after, int mass) {
    String left = table(v3, order, before, mass), right = table(v3, 143 - order, after, mass);
    return v3
        ? "$RXN V3000\nisotope\n  OCL-RS\n\nM  V30 COUNTS 1 1\nM  V30 BEGIN REACTANT\n"
            + left
            + "M  V30 END REACTANT\nM  V30 BEGIN PRODUCT\n"
            + right
            + "M  V30 END PRODUCT\nM  END\n"
        : "$RXN\nisotope\n  OCL-RS\n\n  1  1\n$MOL\n" + left + "$MOL\n" + right;
  }

  private static RDFileParser rd(String data) {
    return new RDFileParser(new StringReader(HEADER + data));
  }

  private static void verify(StereoMolecule m, boolean solid, int mass) {
    assertNotNull(m);
    m.ensureHelperArrays(cHelperCIP);
    assertEquals(4, m.getAllAtoms());
    assertEquals(3, m.getAllBonds());
    int[] id = {-1, -1, -1, -1};
    for (int a = 0; a < 4; a++)
      for (int i = 0; i < 4; i++) if (m.getAtomMapNo(a) == MAP[i]) id[i] = a;
    for (int i = 0; i < 4; i++) {
      int a = id[i];
      assertTrue(a >= 0, "missing map " + MAP[i]);
      assertEquals(Z[i], m.getAtomicNo(a));
      assertEquals(i == 3 ? mass : 0, m.getAtomMass(a));
      assertEquals(0, m.getAtomCharge(a));
      if (i != 0) {
        int b = m.getBond(id[0], a);
        assertTrue(b >= 0);
        assertEquals(1, m.getBondOrder(b));
      }
    }
    int center = id[0];
    assertEquals(1, m.getImplicitHydrogens(center));
    if (mass == 0) {
      assertEquals(cAtomParityNone, m.getAtomParity(center));
      assertEquals(cAtomCIPParityNone, m.getAtomCIPParity(center));
      return;
    }
    // Cl > F > D (or T) > implicit H. A solid C–Cl wedge gives S in this projection.
    assertEquals(solid ? cAtomCIPParitySorP : cAtomCIPParityRorM, m.getAtomCIPParity(center));
    boolean odd = (id[1] > id[2]) ^ (id[1] > id[3]) ^ (id[2] > id[3]);
    assertEquals(solid ^ odd ? cAtomParity2 : cAtomParity1, m.getAtomParity(center));
    assertEquals(cESRTypeAbs, m.getAtomESRType(center));
  }

  private static void verify(Reaction r, boolean before, boolean after, int mass) {
    assertNotNull(r);
    assertEquals(1, r.getReactants());
    assertEquals(1, r.getProducts());
    verify(r.getReactant(0), before, mass);
    verify(r.getProduct(0), after, mass);
  }

  @Test
  void isotopeAndWedgePermutations() {
    for (boolean v3 : new boolean[] {false, true})
      for (int order = 0; order < 144; order++)
        for (int flags = 0; flags < 4; flags++) {
          boolean before = (flags & 1) == 0, after = (flags & 2) == 0;
          var reader = rd("$RFMT\n" + reaction(v3, order, before, after, 2));
          verify(reader.getNextReaction(), before, after, 2);
          assertFalse(reader.hasNext());
        }
  }

  @Test
  void isotopeSpecificity() {
    for (boolean v3 : new boolean[] {false, true})
      for (int mass : new int[] {0, 2, 3}) {
        var rxn = rd("$RFMT\n" + reaction(v3, 0, true, false, mass)).getNextReaction();
        verify(rxn, true, false, mass);
        assertThrows(AssertionError.class, () -> verify(rxn, true, false, mass == 2 ? 3 : 2));
        if (mass != 0) assertThrows(AssertionError.class, () -> verify(rxn, false, false, mass));
      }
  }

  private static final String RXN = "$RFMT\n" + reaction(false, 13, true, false, 2);
  private static final String MOL = "$MFMT $MIREG 207\n" + table(false, 42, false, 3);

  private static String data(String key, String value) {
    return "$DTYPE " + key + "\n$DATUM " + value + "\n";
  }

  @Test
  void writerConnectionTables() throws Exception {
    for (boolean input : new boolean[] {false, true})
      for (boolean output : new boolean[] {false, true})
        for (int mass : new int[] {2, 3}) {
          var r = rd("$RFMT\n" + reaction(input, 47, false, true, mass)).getNextReaction();
          String text =
              output ? new RXNFileV3Creator(r).getRXNfile() : new RXNFileCreator(r).getRXNfile();
          verify(new RXNFileParser().getReaction(text, true), false, true, mass);
          verify(rd("$RFMT\n" + text).getNextReaction(), false, true, mass);
        }
  }

  @Test
  void filePaths() throws Exception {
    String records = HEADER + MOL + data("name", "é β") + MOL + data("last", "yes");
    Path file =
        Files.writeString(dir.resolve("records.rdf"), "\ufeff" + records.replace("\n", "\r\n"));
    for (var reader :
        List.of(
            new RDFileParser(file.toFile()),
            new RDFileParser(file.toString()),
            new RDFileParser(new BufferedReader(new StringReader(records))))) {
      assertTrue(reader.isMoleculeNext());
      assertFalse(reader.isReactionNext());
      verify(reader.getNextMolecule(), false, 3);
      assertEquals(Map.of("name", "é β"), reader.getFieldData());
      verify(reader.getNextMolecule(), false, 3);
      assertEquals(Map.of("last", "yes"), reader.getFieldData());
      assertFalse(reader.hasNext());
      assertNull(reader.getNextMolecule());
      assertEquals(2, reader.getRowCount());
    }
    assertFalse(new RDFileParser(dir.resolve("absent.rdf").toString()).hasNext());
    assertFalse(new RDFileParser(dir.resolve("absent.rdf").toFile()).hasNext());
    assertFalse(rd("").hasNext());
    assertFalse(new RDFileParser(new StringReader("$RDFILE 1\n")).hasNext());
  }

  @Test
  void inlineIdentifiers() {
    for (String id : List.of("", "   ", " $MIREG 0207", "   $MEREG  α  7")) {
      var mol = rd("$MFMT" + id + "\n" + table(false, 23, true, 2));
      var rxn = rd("$RFMT" + id.replace("$M", "$R") + "\n" + reaction(true, 13, false, true, 2));
      String internal = id.contains("IREG") ? "0207" : null;
      String external = id.contains("EREG") ? "α  7" : null;
      if (PIN && id.isEmpty())
        assertThrows(StringIndexOutOfBoundsException.class, mol::getNextMolecule);
      else {
        verify(mol.getNextMolecule(), true, 2);
        String observed = id.isBlank() ? "" : internal != null ? "MIREG 0207" : "$MEREG  α  7";
        assertEquals(PIN ? observed : internal, mol.getIRegNo());
        assertEquals(PIN ? null : external, mol.getERegNo());
      }
      verify(rxn.getNextReaction(), false, true, 2);
      assertEquals(PIN ? null : internal, rxn.getIRegNo());
      assertEquals(PIN ? null : external, rxn.getERegNo());
    }
  }

  private static void readReference(RDFileParser reader, boolean reaction) {
    if (reaction) assertNull(reader.getNextReaction());
    else assertNull(reader.getNextMolecule());
  }

  @Test
  void internalReferences() {
    for (boolean r : new boolean[] {false, true}) {
      String tag = r ? "$RIREG " : "$MIREG ";
      var reader = rd(tag + "012\n" + data("first", "one") + tag + "21\n" + data("second", "two"));
      for (String number : List.of("012", "21")) {
        assertTrue(reader.hasNext());
        assertEquals(r, reader.isReactionNext());
        assertEquals(!r, reader.isMoleculeNext());
        readReference(reader, r);
        assertEquals(number, reader.getIRegNo());
        assertNull(reader.getERegNo());
        assertEquals(
            number.equals("012") ? Map.of("first", "one") : Map.of("second", "two"),
            reader.getFieldData());
      }
      assertFalse(reader.hasNext());
      assertEquals(2, reader.getRowCount());
    }
  }

  @Test
  void externalReferences() {
    for (boolean r : new boolean[] {false, true}) {
      String prefix = r ? "$R" : "$M";
      String ref = prefix + "EREG ext 7\n" + data("name", "second");
      var one = rd(ref);
      assertEquals(!PIN, r ? one.isReactionNext() : one.isMoleculeNext());
      readReference(one, r);
      assertEquals("ext 7", one.getERegNo());
      var reader = rd(prefix + "IREG 7\n" + data("name", "first") + ref);
      readReference(reader, r);
      assertEquals("7", reader.getIRegNo());
      assertEquals(PIN ? "ext 7" : null, reader.getERegNo());
      assertEquals(PIN ? "second" : "first", reader.getFieldData("name"));
      assertEquals(!PIN, reader.hasNext());
      if (!PIN) {
        readReference(reader, r);
        assertNull(reader.getIRegNo());
        assertEquals("ext 7", reader.getERegNo());
        assertEquals("second", reader.getFieldData("name"));
      }
      assertEquals(PIN ? 1 : 2, reader.getRowCount());
    }
  }

  @Test
  void alternatingRecordTypes() {
    for (boolean r : new boolean[] {false, true}) {
      String records = (r ? RXN : MOL) + data("one", "A") + (r ? MOL : RXN) + data("two", "B");
      var p = rd(records);
      if (r) verify(p.getNextReaction(), true, false, 2);
      else verify(p.getNextMolecule(), false, 3);
      assertEquals(PIN ? Map.of("one", "A", "two", "B") : Map.of("one", "A"), p.getFieldData());
      assertEquals(!PIN, p.hasNext());
      if (!PIN) {
        assertEquals(!r, p.isReactionNext());
        assertEquals(r, p.isMoleculeNext());
        if (!r) verify(p.getNextReaction(), true, false, 2);
        else verify(p.getNextMolecule(), false, 3);
        assertEquals(Map.of("two", "B"), p.getFieldData());
      }
      assertFalse(p.hasNext());
      assertEquals(PIN ? 1 : 2, p.getRowCount());
    }
  }

  @Test
  void completeSchema() {
    for (String first : List.of(RXN, MOL)) {
      var p = rd(first + data("x", "a") + first + data("z", "b") + data("x", "c"));
      assertEquals(Set.of("x", "z"), Set.of(p.getFieldNames()));
      assertArrayEquals(new String[] {"x", "z"}, p.getFieldNames());
      assertEquals(2, p.getRowCount());
      assertFalse(p.hasNext());
    }
  }

  @Test
  void referenceSchema() {
    for (boolean r : new boolean[] {false, true}) {
      String ref = r ? "$RIREG 1\n" : "$MIREG 1\n";
      var reader = rd(ref + data("left", "A") + (r ? RXN : MOL) + data("right", "B"));
      assertEquals(PIN ? Set.of() : Set.of("left", "right"), Set.of(reader.getFieldNames()));
      assertEquals(PIN, reader.hasNext());
      if (PIN) {
        if (r) verify(reader.getNextReaction(), true, false, 2);
        else verify(reader.getNextMolecule(), false, 3);
      }
      assertEquals(2, reader.getRowCount());
    }
  }

  @Test
  void unknownTotal() {
    var reader = rd((MOL + data("first", "a")).repeat(1024) + MOL + data("beyond", "b"));
    assertEquals(PIN ? 0 : -1, reader.getRowCount());
    assertArrayEquals(new String[] {"first"}, reader.getFieldNames());
    assertTrue(reader.hasNext());
    assertEquals(PIN ? 1024 : -1, reader.getRowCount());
    verify(reader.getNextMolecule(), false, 3);
    assertEquals("b", reader.getFieldData("beyond"));
    assertEquals(1025, reader.getRowCount());
  }

  @Test
  void scalarText() {
    for (String start : List.of(RXN, MOL)) {
      var reader =
          rd(start + data("one", "a+") + data("two", "$MEREG unique") + data("three", "a  b"));
      if (start.equals(RXN)) verify(reader.getNextReaction(), true, false, 2);
      else verify(reader.getNextMolecule(), false, 3);
      assertEquals(
          Map.of("one", "a+", "two", "$MEREG unique", "three", "a  b"), reader.getFieldData());
    }
  }

  @Test
  void continuedText() {
    String a = "a".repeat(73), b = "b".repeat(80);
    for (String start : List.of(RXN, MOL)) {
      var reader =
          rd(
              start
                  + data("first", "line1\n\n  line3")
                  + data("wrapped", a + "+\n" + b + "+\nend")
                  + data("last", "x\ny"));
      if (start.equals(RXN)) verify(reader.getNextReaction(), true, false, 2);
      else verify(reader.getNextMolecule(), false, 3);
      assertEquals(PIN ? "line1" : "line1\n\n  line3", reader.getFieldData("first"));
      assertEquals(PIN ? a + "+" : a + b + "end", reader.getFieldData("wrapped"));
      assertEquals(PIN ? "x" : "x\ny", reader.getFieldData("last"));
      assertFalse(reader.hasNext());
    }
  }

  @Test
  void truncatedRecords() {
    for (var broken : List.of("$RFMT\nbad\n", "$MFMT $MIREG 8\nbad\n")) {
      var reader = rd(broken);
      assertEquals(0, reader.getFieldNames().length);
      assertFalse(reader.hasNext());
    }
  }

  private static final class InterruptedRead extends BufferedReader {
    final int failAt;
    int calls;
    boolean closed;

    InterruptedRead(String records, int line) {
      super(new StringReader(HEADER + records));
      failAt = line;
    }

    @Override
    public String readLine() throws IOException {
      if (++calls == failAt) throw new IOException("synthetic interruption");
      return super.readLine();
    }

    @Override
    public void close() throws IOException {
      closed = true;
      super.close();
    }
  }

  @Test
  void failedReaderHeader() throws Exception {
    for (int line = 1; line <= 3; line++)
      try (var in = new InterruptedRead(RXN, line)) {
        var reader = new RDFileParser(in);
        assertEquals(PIN, reader.hasNext());
        assertFalse(reader.isMoleculeNext());
        assertFalse(reader.isReactionNext());
        if (PIN) {
          assertThrows(NullPointerException.class, reader::getNextReaction);
          assertThrows(NullPointerException.class, reader::getNextMolecule);
        } else {
          assertNull(reader.getNextReaction());
          assertNull(reader.getNextMolecule());
        }
        assertFalse(in.closed);
        assertEquals(line, in.calls);
        assertNotNull(in.readLine());
      }
  }

  @Test
  void retryableRecord() throws Exception {
    for (boolean reaction : new boolean[] {false, true}) {
      String ref = reaction ? "$RIREG 12\n" : "$MIREG 12\n";
      try (var in = new InterruptedRead(ref + data("key", "value"), 4)) {
        var reader = new RDFileParser(in);
        readReference(reader, reaction);
        assertFalse(in.closed);
        assertTrue(reader.hasNext());
        assertEquals(reaction, reader.isReactionNext());
        assertEquals(!reaction, reader.isMoleculeNext());
        readReference(reader, reaction);
        assertEquals("12", reader.getIRegNo());
        assertEquals("value", reader.getFieldData("key"));
        assertEquals(1, reader.getRowCount());
        assertFalse(reader.hasNext());
      }
    }
  }
}
