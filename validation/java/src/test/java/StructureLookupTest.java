import static com.actelion.research.chem.SSSearcher.*;
import static com.actelion.research.chem.StructureSearchSpecification.*;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.DescriptorHandlerLongFFP512;
import com.actelion.research.chem.descriptor.DescriptorHandlerStandard2DFactory;
import java.util.*;
import java.util.concurrent.ConcurrentLinkedQueue;
import org.junit.jupiter.api.Test;

class StructureLookupTest {
  private static final boolean PIN = true;
  private static final String R = "F[C@](Cl)(Br)I", S = "F[C@@](Cl)(Br)I";
  private static final DescriptorHandlerLongFFP512 FP =
      DescriptorHandlerLongFFP512.getDefaultInstance();

  private static StereoMolecule parse(String s) {
    return new SmilesParser().parseMolecule(s);
  }

  private static StereoMolecule query(String s) {
    var m = parse(s);
    m.setFragment(true);
    return m;
  }

  private static byte[] code(String s) {
    return parse(s).getIDCode().getBytes(UTF_8);
  }

  private static long[] fp(String s) {
    return FP.createDescriptor(parse(s));
  }

  // Database columns are populated before the search, including the separate largest-fragment view.
  private record Entry(
      byte[] id, long[] descriptor, long noStereo, long tautomer, long both, long backbone) {
    Entry(String s) {
      this(
          code(s),
          fp(s),
          CanonizerUtil.getNoStereoHash(parse(s), false),
          CanonizerUtil.getTautomerHash(parse(s), false),
          CanonizerUtil.getNoStereoTautomerHash(parse(s), false),
          CanonizerUtil.getBackboneHash(parse(s), false));
    }
  }

  private record Read(int type, int row, int index, boolean largest) {}

  private static class Source implements StructureSearchDataSource {
    final List<List<Entry[]>> rows = new ArrayList<>();
    final Queue<Read> reads = new ConcurrentLinkedQueue<>();
    final Queue<String> columns = new ConcurrentLinkedQueue<>();
    final Queue<Integer> visited = new ConcurrentLinkedQueue<>();
    boolean supported = true, provide = true;
    int column = 7;

    Source(String... records) {
      for (String record : records) {
        List<Entry[]> row = new ArrayList<>();
        if (!record.isEmpty())
          for (String part : record.split(";")) {
            if (part.equals("?")) {
              var absent = new Entry(null, null, -1, -1, -1, -1);
              row.add(new Entry[] {absent, absent});
            } else {
              String[] pair = part.split("~");
              var full = new Entry(pair[0]);
              row.add(new Entry[] {full, pair.length == 1 ? full : new Entry(pair[1])});
            }
          }
        rows.add(row);
      }
    }

    Entry read(int type, int row, int i, boolean largest) {
      reads.add(new Read(type, row, i, largest));
      return rows.get(row).get(i)[largest ? 1 : 0];
    }

    public boolean isSupportedSearchType(StructureSearchSpecification q) {
      return supported;
    }

    public int getRowCount() {
      return rows.size();
    }

    public int getStructureCount(int row) {
      visited.add(row);
      return rows.get(row).size();
    }

    public int getDescriptorColumn(String name) {
      columns.add(name);
      return column;
    }

    public Object getDescriptor(int col, int row, int i, boolean largest) {
      var e = read(TYPE_SIMILARITY, row, i, largest);
      return provide && col == column ? e.descriptor : null;
    }

    public byte[] getIDCode(int row, int i, boolean largest) {
      return read(TYPE_EXACT_STRICT, row, i, largest).id;
    }

    public long getNoStereoCode(int row, int i, boolean largest) {
      return read(TYPE_EXACT_NO_STEREO, row, i, largest).noStereo;
    }

    public long getTautomerCode(int row, int i, boolean largest) {
      return read(TYPE_TAUTOMER, row, i, largest).tautomer;
    }

    public long getNoStereoTautomerCode(int row, int i, boolean largest) {
      return read(TYPE_TAUTOMER_NO_STEREO, row, i, largest).both;
    }

    public long getBackboneCode(int row, int i, boolean largest) {
      return read(TYPE_BACKBONE_NO_STEREO, row, i, largest).backbone;
    }
  }

  private static StructureSearchSpecification spec(int type, String... queries) {
    byte[][] ids = Arrays.stream(queries).map(StructureLookupTest::code).toArray(byte[][]::new);
    return new StructureSearchSpecification(type, ids, null, null, 0);
  }

  private static StructureSearchSpecification similarity(
      String smiles, boolean largest, Object[] provided) {
    var q =
        new StructureSearchSpecification(
            TYPE_SIMILARITY, new byte[][] {code(smiles)}, provided, "FragFp", 1);
    q.setLargestFragmentOnly(largest);
    assertNull(q.validate());
    return q;
  }

  private static void check(Source src, StructureSearchSpecification q, int... expected) {
    var search = new StructureSearch(q, src, null, null, null);
    search.setTimeLimit(0);
    int[] hits = search.start();
    assertEquals("successful", search.getCompletionStatus());
    Arrays.sort(hits);
    assertArrayEquals(expected, hits);
  }

  @Test
  void sourceContract() {
    StructureSearchDataSource src = new Source("", "?;CCO.NN~CCO");
    assertEquals(2, src.getRowCount());
    assertEquals(0, src.getStructureCount(0));
    assertEquals(2, src.getStructureCount(1));
    assertTrue(src.isSupportedSearchType(spec(TYPE_EXACT_STRICT, "CCO")));
    int column = src.getDescriptorColumn("FragFp");
    assertArrayEquals(fp("CCO"), (long[]) src.getDescriptor(column, 1, 1, true));
    assertArrayEquals(code("CCO.NN"), src.getIDCode(1, 1, false));
    assertNull(src.getIDCode(1, 0, false));
    long sentinel = StructureSearchDataSource.SEARCH_TYPE_NOT_SUPPORTED;
    assertEquals(sentinel, src.getNoStereoCode(1, 0, true));
    assertEquals(sentinel, src.getTautomerCode(1, 0, true));
    assertEquals(sentinel, src.getNoStereoTautomerCode(1, 0, true));
    assertEquals(sentinel, src.getBackboneCode(1, 0, true));
  }

  @Test
  void identityChannels() {
    for (int type :
        new int[] {
          TYPE_EXACT_STRICT,
          TYPE_EXACT_NO_STEREO,
          TYPE_TAUTOMER,
          TYPE_TAUTOMER_NO_STEREO,
          TYPE_BACKBONE_NO_STEREO
        }) {
      var src = new Source("", "?", "CCN;CC=O;CC=O", "C=CO", "CCO", R, S, "CCN");
      int[] expected =
          switch (type) {
            case TYPE_EXACT_STRICT -> new int[] {2, 5};
            case TYPE_EXACT_NO_STEREO -> new int[] {2, 5, 6};
            case TYPE_TAUTOMER -> new int[] {2, 3, 5};
            case TYPE_TAUTOMER_NO_STEREO -> new int[] {2, 3, 5, 6};
            default -> new int[] {2, 3, 4, 5, 6};
          };
      check(src, spec(type, "CC=O", R), expected);
      assertTrue(src.columns.isEmpty());
      assertTrue(src.reads.stream().allMatch(r -> r.type == type && !r.largest && r.index < 2));
      assertTrue(src.reads.contains(new Read(type, 2, 1, false)));
      var salt = new Source("CCO", "CCO.NN~CCO", "CCN");
      check(salt, spec(type | MODE_LARGEST_FRAGMENT_ONLY, "CCO.NN"), 0, 1);
      assertTrue(salt.reads.stream().allMatch(r -> r.type == type && r.largest));
    }
  }

  @Test
  void unsupportedAndFiltered() {
    var src = new Source("CCO", "CCO", "CCO");
    src.supported = false;
    var calls = new ConcurrentLinkedQueue<Integer>();
    StructureSearchController filter =
        row -> {
          calls.add(row);
          return row != 1;
        };
    var search = new StructureSearch(spec(TYPE_TAUTOMER, "CCO"), src, filter, null, null);
    assertNull(search.start());
    assertEquals("unsupported search type", search.getCompletionStatus());
    assertTrue(calls.isEmpty() && src.visited.isEmpty());
    src.supported = true;
    var missing = new StructureSearch(spec(TYPE_TAUTOMER), src, filter, null, null);
    assertNull(missing.start());
    assertEquals("query missing", missing.getCompletionStatus());
    assertTrue(calls.isEmpty() && src.visited.isEmpty());
    assertFalse(filter.rowQualifies(1));
    calls.clear();
    search.setTimeLimit(1);
    search.setTimeLimit(0);
    int[] result = search.start();
    Arrays.sort(result);
    assertArrayEquals(new int[] {0, 2}, result);
    assertEquals(List.of(0, 1, 2), calls.stream().sorted().toList());
    assertFalse(src.visited.contains(1));
    assertEquals("successful", search.getCompletionStatus());
  }

  @Test
  void suppliedDescriptors() {
    for (boolean largest : List.of(false, true)) {
      var src = new Source("", "?", "CCO.NN~CCO", "CCO", "CCN");
      var q = similarity("CCO.NN", largest, new Object[] {fp(largest ? "CCO" : "CCO.NN")});
      check(src, q, largest ? new int[] {2, 3} : new int[] {2});
      assertEquals(List.of("FragFp"), List.copyOf(src.columns));
      assertTrue(
          src.reads.stream().allMatch(r -> r.type == TYPE_SIMILARITY && r.largest == largest));
      src.column = -1; // The source itself provides the descriptor on demand.
      src.reads.clear();
      check(src, q, largest ? new int[] {2, 3} : new int[] {2});
      assertFalse(src.reads.stream().anyMatch(r -> r.type == TYPE_EXACT_STRICT && r.row > 1));
    }
    var empty = new Source("CCO");
    empty.provide = false;
    check(empty, similarity("CCO", false, null));
    assertEquals(List.of(new Read(TYPE_SIMILARITY, 0, 0, false)), List.copyOf(empty.reads));
  }

  // search-009
  @Test
  void generatedDescriptors() {
    for (String mix : List.of("CCO.NN", "NN.CCO", "CCO.Cl", "CC[O-].[Na+]")) {
      var src = new Source("CCO", "CCN");
      check(src, similarity(mix, true, null), PIN ? new int[] {} : new int[] {0});
      check(src, similarity(mix, false, null));
    }
    for (boolean largest : List.of(false, true)) {
      var src = new Source("", "?", "CCN;CCO.NN~CCO", "CCO", "CCN");
      src.column = -1;
      src.provide = false;
      for (boolean supplied : List.of(false, true)) {
        src.reads.clear();
        var q =
            similarity(
                "CCO.NN", largest, supplied ? new Object[] {fp(largest ? "CCO" : "CCO.NN")} : null);
        check(src, q, PIN ? new int[] {} : largest ? new int[] {2, 3} : new int[] {2});
        assertEquals(
            PIN ? 0 : 5, src.reads.stream().filter(r -> r.type == TYPE_EXACT_STRICT).count());
        assertTrue(src.reads.stream().allMatch(r -> r.largest == largest));
      }
    }
    var mixed =
        new StructureSearchSpecification(
            TYPE_SIMILARITY | MODE_LARGEST_FRAGMENT_ONLY,
            new byte[][] {code("CCO.NN"), code("CCN.O")},
            new Object[] {fp("CCO"), null},
            "FragFp",
            1);
    // Record exactly which query molecules were sent for descriptor generation.
    var inputs = new ConcurrentLinkedQueue<String>();
    var factory =
        new DescriptorHandlerStandard2DFactory() {
          public DescriptorHandlerLongFFP512 getDefaultDescriptorHandler(String name) {
            return new DescriptorHandlerLongFFP512() {
              public long[] createDescriptor(StereoMolecule m) {
                inputs.add(new Canonizer(m).getIDCode());
                return super.createDescriptor(m);
              }
            };
          }
        };
    var search = new StructureSearch(mixed, new Source("CCO", "CCN", "CCCl"), null, null, factory);
    int[] ids = search.start();
    Arrays.sort(ids);
    assertArrayEquals(PIN ? new int[] {} : new int[] {0, 1}, ids);
    var expected = PIN ? List.of("CCO.NN", "CCN.O") : List.of("CCN");
    assertEquals(
        expected.stream().map(s -> parse(s).getIDCode()).sorted().toList(),
        inputs.stream().sorted().toList());
  }

  @Test
  void singleSubstructure() {
    var q =
        new StructureSearchSpecification(
            TYPE_SUBSTRUCTURE | MODE_LARGEST_FRAGMENT_ONLY,
            new byte[][] {query("CO").getIDCode().getBytes(UTF_8)},
            null,
            null,
            0);
    var src = new Source("CCO", "CO.CCO~CCO", "CCN", "CCC.CO~CCC");
    check(src, q, 0, 1, 3);
    q.setSingleMatchOnly(true);
    check(src, q, 0, 3);
    assertTrue(src.reads.stream().noneMatch(Read::largest));
    assertEquals(List.of("FragFp", "FragFp"), List.copyOf(src.columns));
  }

  @Test
  void graphFeatures() {
    int mode = cDefaultMatchMode | cMatchAtomMass;
    var s = new SSSearcher(mode);
    s.setMol(query("CO"), parse("[13CH3]O"));
    s.setupAtomAndBondFeatures(mode);
    assertFalse(s.areAtomsSimilar(0, 0));
    assertTrue(s.areAtomsSimilar(1, 1));
    assertFalse(s.isFragmentInMolecule());
    s.setMolecule(parse("CC(=O)O"));
    s.setupAtomAndBondFeatures(mode);
    assertFalse(s.areAtomsSimilar(2, 0));
    assertTrue(s.areAtomsSimilar(2, 1));
    assertFalse(s.areBondsSimilar(1, 0));
    assertTrue(s.areBondsSimilar(2, 0));
    assertTrue(s.isFragmentInMolecule());
    s.setFragment(query("C=O"));
    s.setupAtomAndBondFeatures(mode);
    assertTrue(s.areBondsSimilar(1, 0));
    assertFalse(s.areBondsSimilar(2, 0));
    assertEquals(1, s.findFragmentInMolecule());
  }

  @Test
  void stopAndReuse() {
    var s =
        new SSSearcher() {
          boolean halted;

          public boolean areAtomsSimilar(int a, int b) {
            if (!halted) {
              halted = true;
              stop();
              return false;
            }
            return super.areAtomsSimilar(a, b);
          }
        };
    s.setMol(query("CO"), parse("COCCO"));
    assertEquals(0, s.findFragmentInMolecule());
    assertTrue(s.halted);
    // A stop request between searches must not cancel the next run.
    s.stop();
    assertEquals(3, s.findFragmentInMolecule());
  }
}
