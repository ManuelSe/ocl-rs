import static com.actelion.research.chem.AtomTypeCalculator.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class AtomTypeAuditTest {
  private static final int MODE = 32190;
  private static final String DEREP = "/resources/derep.typ";

  record Table(String path, int rows, long total, long benzene, String sha256) {}

  private static List<Table> tables() {
    return List.of(
        new Table(DEREP, 11623, 2954526, 179913,
            "24a15112bdff9151d8febd9c0d6fa3abe8d7600fd9cf33782860b74fcec7d467"),
        new Table("/resources/drugbank510.typ", 5041, 152350, 21709,
            "49d2e74e114370e7013b464f575c6de4b28a2199ba368b277dc599b715b6e4ff"),
        new Table("/resources/drugbank_nosugar.typ", 4912, 141884, 21508,
            "cb8c52e55b8591d0212750bfd4f4438231ab12e406ccb6c14ec1dc2703d90684"));
  }

  @Test void bundledTables(@TempDir Path dir) throws Exception {
    assertEquals(MODE, cPropertiesForMutator);
    for (var table : tables()) {
      byte[] bytes;
      try (var in = AtomTypeAuditTest.class.getResourceAsStream(table.path)) {
        assertNotNull(in);
        bytes = in.readAllBytes();
      }
      assertEquals(table.sha256, HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(bytes)));
      var lines = new String(bytes, StandardCharsets.UTF_8).lines().toList();
      assertEquals("AtomTypeList v1.1", lines.get(0));
      assertEquals("32190", lines.get(1));
      assertEquals(table.rows + 10, lines.size());
      var list = new AtomTypeList(table.path, MODE);
      double sum = 0;
      for (int r = 0; r < 8; r++) {
        float value = Float.parseFloat(lines.get(r + 2));
        assertEquals(value, list.getRingSizeAdjust(r));
        if (r < 3) assertEquals(0.0f, value);
        else assertTrue(value > 0);
        sum += value;
      }
      assertEquals(1.0, sum, Math.ulp(1.0f));
      var counts = new TreeMap<Long,Integer>();
      for (String line : lines.subList(10, lines.size())) {
        String[] fields = line.split("\\t", -1);
        assertEquals(2, fields.length);
        long key = Long.parseLong(fields[0]);
        int n = Integer.parseInt(fields[1]);
        assertTrue(n > 0 && (counts.isEmpty() || key > counts.lastKey()));
        counts.put(key, n);
      }
      assertEquals(table.total, counts.values().stream().mapToLong(Integer::longValue).sum());
      assertEquals(counts, list.getAtomTypeList());
      assertEquals(table.benzene, list.getCountFromType(pack(0x4c2, 0x342, 0x342)));
      list.calculateProbabilities();
      long denominator = table.total / table.rows;
      for (var e : counts.entrySet()) {
        assertEquals(e.getValue().intValue(), list.getCountFromType(e.getKey()));
        assertEquals((double)e.getValue() / denominator, list.getProbabilityFromType(e.getKey()));
      }
      Path out = dir.resolve("copy.typ");
      list.writeTypeFile(out.toString());
      assertEquals(lines, Files.readAllLines(out));
    }
  }

  @Test void invalidInputs() throws Exception {
    for (var table : tables()) {
      var e = assertThrows(Exception.class, () -> new AtomTypeList(table.path, cPropertiesAll));
      assertEquals("Incompatible atom type mode.", e.getMessage());
    }
    var list = new AtomTypeList(DEREP, MODE);
    assertThrows(NullPointerException.class, () -> list.getProbabilityFromType(2686978));
    list.calculateProbabilities();
    assertThrows(NullPointerException.class, () -> list.getProbabilityFromType(-1));
    assertThrows(NullPointerException.class, () -> list.getCountFromType(-1));
    assertThrows(IndexOutOfBoundsException.class, () -> list.getRingSizeAdjust(8));
    var unsupported = assertThrows(Exception.class, () -> getAtomType(Runner.parse("[He]"), 0));
    assertEquals("unsupported atomicNo:2", unsupported.getMessage());
  }

  // Descriptor fields in increasing numeric order, starting with the least significant.
  private static long pack(int center, int... neighbours) {
    long code = center;
    for (int i = 0; i < neighbours.length; i++) code |= (long)neighbours[i] << (15 + 11 * i);
    return code;
  }

  @Test void atomAndBondFields() throws Exception {
    assertEquals(2, getAtomType(Runner.parse("C"), 0));
    assertEquals(pack(2, 0x24), getAtomType(Runner.parse("C=O"), 0));
    assertEquals(pack(2, 0x33), getAtomType(Runner.parse("C#N"), 0, MODE));
    assertEquals(pack(3, 0x32), getAtomType(Runner.parse("C#N"), 1, MODE));
    assertEquals(pack(0x2003, 0x12), getAtomType(Runner.parse("C[NH3+]"), 1, MODE));
    assertEquals(0x2009, getAtomType(Runner.parse("[Cl-]"), 0, MODE));
    assertEquals(0x4003, getAtomType(Runner.parse("NCC(=O)O"), 0, cPropertiesAtomCharged));
    assertEquals(3, getAtomType(Runner.parse("NCCO"), 0, cPropertiesAtomCharged));
    assertEquals(0x802, getAtomType(Runner.parse("C=CC"), 2, cPropertiesAtomAllylic));
    assertEquals(0x1002, getAtomType(Runner.parse("CC(=O)O"), 0, cPropertiesAtomStabilized));
    var neopentane = Runner.parse("CC(C)(C)C");
    assertEquals(pack(2, 0xd2), getAtomType(neopentane, 0));
    assertEquals(pack(2, 0x52), getAtomType(neopentane, 0, MODE));
    assertEquals(pack(2, 0x12,0x12,0x12,0x12), getAtomType(neopentane, 1, MODE));
    for (String t : List.of("CO", "CN", "CF")) {
      assertEquals(pack(2, 0x15), getAtomType(Runner.parse(t), 0, cPropertiesForSolubility));
      assertEquals(pack(2, 0x15), getAtomType(Runner.parse(t), 0, cPropertiesForCLogP));
    }
    assertEquals(pack(2, 0x14), getAtomType(Runner.parse("CO"), 0, MODE));
    assertEquals(pack(2, 0x13), getAtomType(Runner.parse("CN"), 0, MODE));
  }

  @Test void independentNeighbourOrder() throws Exception {
    var halogens = List.of("F","Cl","Br","I");
    for (String a : halogens) for (String b : halogens) if (!a.equals(b))
      for (String c : halogens) if (!c.equals(a) && !c.equals(b)) {
        String d = halogens.stream().filter(x -> !List.of(a,b,c).contains(x)).findFirst().orElseThrow();
        for (String label : List.of("[C@]", "[C@@]", "[13C@]")) {
          var m = Runner.parse(a + label + "(" + b + ")(" + c + ")" + d);
          assertEquals(pack(2, 0x15,0x19,0x1d,0x1e), getAtomType(m, 1, MODE));
          assertEquals(pack(2, 0x15,0x19,0x19,0x19), getAtomType(m, 1, cPropertiesForSolubility));
        }
      }
    var explicit = new SmilesParser(SmilesParser.MODE_MAKE_HYDROGEN_EXPLICIT).parseMolecule("[H]C([H])([H])O");
    explicit.ensureHelperArrays(Molecule.cHelperRings);
    assertEquals(5, explicit.getAllAtoms());
    for (int i = 0; i < explicit.getAtoms(); i++)
      if (explicit.getAtomicNo(i) == 6) assertEquals(pack(2, 0x14), getAtomType(explicit, i, MODE));
  }

  @Test void ringEncoding() throws Exception {
    for (int n = 3; n <= 12; n++) {
      var m = Runner.parse("C1" + "C".repeat(n-1) + "1");
      int size = Math.min(n, 9) - 2;
      int center = 2 | (size << 4) | (n <= 10 ? 0x80 : 0);
      int adjacent = n <= 7 ? 0x152 : 0x52;
      for (int i = 0; i < n; i++) {
        assertEquals(pack(center, adjacent, adjacent), getAtomType(m, i, MODE));
        assertEquals(pack(n <= 7 ? 0x42 : 2, 0x12,0x12), getAtomType(m, i, cPropertiesForCLogP));
      }
    }
    for (String benzene : List.of("c1ccccc1", "C1=CC=CC=C1"))
      for (int i = 0; i < 6; i++)
        assertEquals(pack(0x4c2, 0x342,0x342), getAtomType(Runner.parse(benzene), i, MODE));
  }

  @Test void trainingPopulation() {
    var list = new AtomTypeList(MODE);
    var cache = new TreeSet<String>();
    list.processMolecule(null, cache);
    for (int n : new int[]{9, 51}) list.processMolecule(Runner.parse("C".repeat(n)), cache);
    var metal = Runner.parse("C".repeat(10));
    metal.addBond(0, metal.addAtom(11), Molecule.cBondTypeSingle);
    list.processMolecule(metal, cache);
    assertTrue(cache.isEmpty());
    assertTrue(list.getAtomTypeList().isEmpty());
    for (int n : new int[]{10, 50}) list.processMolecule(Runner.parse("C".repeat(n)), cache);
    var labelled = Runner.parse("[13CH3]" + "C".repeat(9) + ".[Na+]");
    list.processMolecule(labelled, cache);
    assertEquals(10, labelled.getAllAtoms());
    assertEquals(0, labelled.getAtomMass(0));
    assertEquals(2, cache.size());
    list.finalizeProcessMolecules();
    assertEquals(Map.of(pack(2, 0x52), 4, pack(2, 0x12,0x52), 4, pack(2, 0x52,0x52), 52),
        list.getAtomTypeList());
    for (int r = 0; r < 8; r++) assertEquals(0, list.getRingSizeAdjust(r));
    list.calculateProbabilities();
    assertEquals(52.0 / 20, list.getProbabilityFromType(pack(2, 0x52,0x52)));
  }

  @Test void trainingRingsAndStereo() {
    var list = new AtomTypeList(MODE);
    var cache = new TreeSet<String>();
    for (int n = 3; n <= 8; n++)
      list.processMolecule(Runner.parse("C".repeat(11-n) + "1" + "C".repeat(n-1) + "1"), cache);
    list.processMolecule(Runner.parse("CCCCc1ccccc1"), cache);
    list.processMolecule(Runner.parse("c1ccccc1CCCC"), cache);
    for (String stereo : List.of("@", "@@"))
      list.processMolecule(Runner.parse("C[C" + stereo + "H](O)CCCCCCC"), cache);
    assertEquals(8, cache.size());
    assertEquals(80, list.getAtomTypeList().values().stream().mapToInt(Integer::intValue).sum());
    list.finalizeProcessMolecules();
    for (int r = 0; r < 8; r++)
      assertEquals((r < 3 ? 0 : r == 6 ? 2 : 1) / 6f, list.getRingSizeAdjust(r));
  }

  @Test void sdfAndText(@TempDir Path dir) throws Exception {
    Path sdf = dir.resolve("training.sdf");
    var records = new StringBuilder();
    for (int n : new int[]{9,10,10,11})
      records.append(new MolfileCreator(Runner.parse("C".repeat(n))).getMolfile()).append("$$$$\n");
    Files.writeString(sdf, records);
    var list = new AtomTypeList(sdf.toString(), MODE);
    assertEquals(Map.of(pack(2, 0x52), 4, pack(2, 0x12,0x52), 4, pack(2, 0x52,0x52), 13),
        list.getAtomTypeList());
    Path text = dir.resolve("training.tsv");
    list.writeTextFile(text.toString(), MODE);
    var rows = Files.readAllLines(text);
    assertEquals(4, rows.size());
    assertTrue(rows.get(0).startsWith("AtomType\tFrequency\tAtomicNo-Code\tRingsize"));
    assertEquals("2686978\t4\tCarbon\t0\tno\tno\tno\tno\tno\t0\t1\tCarbon\tyes\tno\tno\tno", rows.get(1));
  }

  private static AtomTypeList twoRows(int first, int second) {
    var list = new AtomTypeList(MODE);
    list.getAtomTypeList().put(pack(2, 0x52), first);
    list.getAtomTypeList().put(pack(2, 0x12,0x52), second);
    list.finalizeProcessMolecules();
    list.calculateProbabilities();
    return list;
  }

  @Test void integerMeanControl() {
    var small = twoRows(1, 4);
    assertEquals(0.5, small.getProbabilityFromType(pack(2, 0x52)));
    assertEquals(2.0, small.getProbabilityFromType(pack(2, 0x12,0x52)));
    var limit = twoRows((1 << 30) - 1, 1 << 30);
    assertEquals(1.0, limit.getProbabilityFromType(pack(2, 0x52)));
    assertEquals((double)(1 << 30) / ((1 << 30) - 1), limit.getProbabilityFromType(pack(2, 0x12,0x52)));
  }

  @Test void countSumOverflow() throws Exception {
    var limit = twoRows(1 << 30, 1 << 30);
    assertEquals(-1.0, limit.getProbabilityFromType(pack(2, 0x52))); // atomtype-001
    var large = new AtomTypeList(DEREP, MODE);
    large.getAtomTypeList().replaceAll((key, value) -> Math.multiplyExact(value, 1000));
    long sum = large.getAtomTypeList().values().stream().mapToLong(Integer::longValue).sum();
    assertEquals(2954526000L, sum);
    large.calculateProbabilities();
    for (var e : large.getAtomTypeList().entrySet()) {
      long denominator = (int)sum / large.getAtomTypeList().size(); // atomtype-001
      assertEquals((double)e.getValue() / denominator, large.getProbabilityFromType(e.getKey()));
    }
  }
}
