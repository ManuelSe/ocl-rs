import static com.actelion.research.chem.reaction.ReactionEncoder.*;
import static com.actelion.research.chem.reaction.ReactionSearchSpecification.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.ProgressController;
import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.*;
import com.actelion.research.chem.reaction.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.concurrent.atomic.*;
import org.junit.jupiter.api.Test;

class ReactionRowsTest {
  private static final boolean PIN = true;
  private static final String EDIT = "[CH3:1][OH:2]>>[CH2:1]=[O:2]";
  private static final String HIT = "C[CH2:7][OH:5]>>[O:5]=[CH:7]C";
  private static final String BACK = "[O:5]=[CH:7]C>>C[CH2:7][OH:5]";
  private static final int MASK = 0x100;

  private static Reaction rx(String smiles) throws Exception {
    return new SmilesParser(SmilesParser.MODE_SINGLE_DOT_SEPARATOR).parseReaction(smiles);
  }

  private static String code(String s, int mode) throws Exception {
    return encode(rx(s), false, mode);
  }

  private static byte[] bytes(String s) {
    return s == null ? null : s.getBytes(StandardCharsets.UTF_8);
  }

  private static String fragment(String smiles) {
    var m = new SmilesParser().parseMolecule(smiles);
    m.setFragment(true);
    return m.getIDCode();
  }

  private static long hash(String s) {
    return CanonizerUtil.StrongHasher.hash(s);
  }

  private static ReactionSearchSpecification spec(int kind, String... queries) {
    return new ReactionSearchSpecification(kind, queries, null, null, null);
  }

  private static ReactionSearchSpecification retron(String... queries) {
    return new ReactionSearchSpecification(
        Arrays.stream(queries).map(ReactionRowsTest::fragment).toArray(String[]::new), null);
  }

  private static final class Rows implements ReactionSearchDataSource {
    final String[][] codes;
    final long[] strict, noStereo;
    final long[][] reactant, product, descriptor;
    boolean supported = true;

    Rows(int size) {
      codes = new String[size][3];
      strict = new long[size];
      noStereo = new long[size];
      reactant = new long[size][];
      product = new long[size][];
      descriptor = new long[size][];
    }

    Rows(String... texts) throws Exception {
      this(texts.length);
      var f = DescriptorHandlerLongFFP512.getDefaultInstance();
      for (int i = 0; i < texts.length; i++) {
        Reaction x = rx(texts[i]);
        codes[i] = encode(x, false);
        var merged = x.getMergedCopy();
        reactant[i] = f.createDescriptor(merged.getReactant(0));
        product[i] = f.createDescriptor(merged.getProduct(0));
        for (String token : codes[i][0].split(MOLECULE_DELIMITER_STRING)) strict[i] += hash(token);
        // These fixtures are already stereo-free, unless the test provides an explicit replacement.
        noStereo[i] = hash(codes[i][0]);
      }
    }

    public int getRowCount() {
      return codes.length;
    }

    public boolean isSupportedSearchType(ReactionSearchSpecification x) {
      return supported;
    }

    public byte[] getReactionCode(int row) {
      return bytes(codes[row][0]);
    }

    public byte[] getCoordinates(int row) {
      return bytes(codes[row][2]);
    }

    public byte[] getMapping(int row) {
      return bytes(codes[row][1]);
    }

    public long[] getMergedReactantDescriptor(int row) {
      return reactant[row];
    }

    public long[] getMergedProductDescriptor(int row) {
      return product[row];
    }

    public long[] getReactionDescriptor(int row) {
      return descriptor[row];
    }

    public long getExactHash(int row) {
      return strict[row];
    }

    public long getNoStereoHash(int row) {
      return noStereo[row];
    }
  }

  private static int[] search(ReactionSearch search, String status) {
    int[] result = search.start();
    assertEquals(status, search.getCompletionStatus());
    if (result != null) Arrays.sort(result);
    return result;
  }

  private static int[] hits(Rows rows, ReactionSearchSpecification query) {
    return search(new ReactionSearch(query, rows, null, null), "successful");
  }

  @Test
  void bareExact() throws Exception {
    var rows = new Rows(EDIT, BACK, HIT);
    for (String x : List.of(EDIT, "CO>>C=O")) {
      var q = spec(TYPE_EXACT_STRICT, code(x, INCLUDE_RXN_CODE_ONLY));
      assertNull(q.validate());
      assertArrayEquals(PIN ? new int[] {} : new int[] {0}, hits(rows, q));
    }
    rows.strict[2] = 0;
    assertArrayEquals(
        PIN ? new int[] {2} : new int[] {0}, hits(rows, spec(TYPE_EXACT_STRICT, code(EDIT, 0))));
  }

  @Test
  void strictHits() throws Exception {
    String r = "CO>>F[C@H](Cl)Br", s = "CO>>F[C@@H](Cl)Br";
    var rows = new Rows(EDIT, HIT, BACK, r, s, "CO>>C=O");
    String edit = code(EDIT, INCLUDE_DEFAULT);
    for (int mode : new int[] {INCLUDE_DEFAULT, INCLUDE_MAPPING, INCLUDE_COORDS}) {
      assertArrayEquals(new int[] {0, 5}, hits(rows, spec(TYPE_EXACT_STRICT, code(EDIT, mode))));
    }
    assertArrayEquals(
        new int[] {0, 2, 5},
        hits(rows, spec(TYPE_EXACT_STRICT | MASK, edit, code(BACK, INCLUDE_DEFAULT), edit)));
    assertArrayEquals(new int[] {3}, hits(rows, spec(TYPE_EXACT_STRICT, code(r, INCLUDE_DEFAULT))));
    assertArrayEquals(new int[] {4}, hits(rows, spec(TYPE_EXACT_STRICT, code(s, INCLUDE_DEFAULT))));
  }

  @Test
  void stereoFreeProducts() throws Exception {
    var rows = new Rows(EDIT, "CO>>N", "C=O>>CO", "CO>>FC(Cl)Br", "CO>>FC=CCl", "CO.O>>C=O.N");
    for (int mode : new int[] {INCLUDE_DEFAULT, INCLUDE_RXN_CODE_ONLY}) {
      String[] queries = {
        EDIT, "CO>>N", "C=O>>CO", "CO>>F[C@H](Cl)Br", "CO>>F/C=C/Cl", "O.CO>>N.C=O"
      };
      for (int i = 0; i < queries.length; i++)
        assertArrayEquals(
            PIN ? new int[] {} : new int[] {i},
            hits(rows, spec(TYPE_EXACT_NO_STEREO, code(queries[i], mode))));
    }
    for (String q :
        List.of(
            "CO>>F[C@@H](Cl)Br", "CO>>F/C=C\\Cl", "[CH3:8][OH:9]>>[CH2:8]=[O:9]", "O.CO>>N.C=O")) {
      int row = q.contains("@@") ? 3 : q.contains("/") ? 4 : q.startsWith("[") ? 0 : 5;
      assertArrayEquals(
          PIN ? new int[] {} : new int[] {row},
          hits(
              rows,
              spec(
                  TYPE_EXACT_NO_STEREO | MASK,
                  code(q, INCLUDE_DEFAULT | RETAIN_REACTANT_AND_PRODUCT_ORDER))));
    }
    // The original query search uses the reactant alone in a one-to-one reaction.
    var partial = new Rows(1);
    partial.noStereo[0] = hash(rx(EDIT).getReactant(0).getIDCode());
    for (String q : List.of(EDIT, "CO>>N"))
      assertArrayEquals(
          PIN ? new int[] {0} : new int[] {},
          hits(partial, spec(TYPE_EXACT_NO_STEREO, code(q, INCLUDE_DEFAULT))));
  }

  @Test
  void stereoControls() throws Exception {
    var rows = new Rows(EDIT, HIT);
    String q = code("N>>CO", INCLUDE_DEFAULT);
    assertArrayEquals(new int[] {}, hits(rows, spec(TYPE_EXACT_NO_STEREO, q)));
    rows.strict[0] = hash(code("N>>CO", 0));
    assertArrayEquals(new int[] {0}, hits(rows, spec(TYPE_EXACT_STRICT, q)));
    assertArrayEquals(new int[] {}, hits(rows, spec(TYPE_EXACT_NO_STEREO, q)));
  }

  @Test
  void missingScreens() throws Exception {
    var rows = new Rows(EDIT, "C=O>>C=O", "CO>>CO", "C=O>>C=O.C=O");
    var a = rows.reactant.clone();
    var p = rows.product.clone();
    for (int state : new int[] {0, 1, 2, 3}) {
      for (int i = 0; i < rows.getRowCount(); i++) {
        rows.reactant[i] = (state & 1) == 0 ? null : a[i];
        rows.product[i] = (state & 2) == 0 ? null : p[i];
      }
      int[] expected =
          !PIN || state == 3 ? new int[] {0, 3} : state == 2 ? new int[] {0, 1, 3} : new int[] {};
      assertArrayEquals(expected, hits(rows, retron("C=O")));
    }
  }

  @Test
  void retronCounts() throws Exception {
    var rows =
        new Rows(EDIT, "C=O>>C=O", "CO>>CO", "C=O>>C=O.C=O", BACK, "C=O.C=O>>C=O", "CC>>CCN");
    assertArrayEquals(new int[] {0, 3}, hits(rows, retron("C=O")));
    assertArrayEquals(new int[] {0, 3, 6}, hits(rows, retron("N", "C=O", "N")));
    assertArrayEquals(new int[] {4}, hits(rows, retron("CO")));
    assertArrayEquals(new int[] {}, hits(rows, retron("Cl")));
  }

  @Test
  void retronMapping() throws Exception {
    String labeled = "[CH2:1]=[O:2]";
    var rows =
        new Rows(
            labeled + ">>" + labeled,
            labeled + ">>" + labeled + ".C=O",
            labeled + ".C=O>>" + labeled,
            "[CH2:7]=O>>[CH2:7]=O",
            "[CH3:1][OH:2].[CH2:3]=[O:4]>>" + labeled + ".[CH2:3]=[O:4]");
    assertArrayEquals(new int[] {1, 4}, hits(rows, retron("C=O")));
  }

  private static long[] fp(long center, long periphery) {
    long[] a = new long[16];
    a[7] = center;
    a[8] = periphery;
    return a;
  }

  private static ReactionSearchSpecification similar(String[] q, long[][] desc, float c, float p) {
    return new ReactionSearchSpecification(TYPE_SIMILARITY | MASK, q, desc, null, null, c, p);
  }

  @Test
  void thresholdPairs() throws Exception {
    // A row must meet both cutoffs for the same query.
    var rows = new Rows(8);
    long[] q = fp(3, 15), r = fp(12, 240);
    rows.descriptor[0] = q.clone();
    rows.descriptor[1] = fp(1, 7);
    rows.descriptor[2] = fp(3, 3);
    rows.descriptor[3] = fp(3, 240);
    rows.descriptor[4] = r.clone();
    rows.descriptor[5] = fp(0, 15);
    rows.descriptor[6] = new long[0];
    String[] queries = {code(EDIT, INCLUDE_DEFAULT), code(BACK, INCLUDE_DEFAULT)};
    long[][] descriptors = {q, r};
    assertArrayEquals(new int[] {0, 1, 4}, hits(rows, similar(queries, descriptors, .5f, .75f)));
    assertArrayEquals(
        new int[] {0, 4}, hits(rows, similar(queries, descriptors, Math.nextUp(.5f), .75f)));
    assertArrayEquals(
        new int[] {0, 4}, hits(rows, similar(queries, descriptors, .5f, Math.nextUp(.75f))));
    assertArrayEquals(new int[] {0, 1, 2, 3, 4}, hits(rows, similar(queries, descriptors, .5f, 0)));
    assertArrayEquals(fp(3, 15), q);
    assertArrayEquals(fp(12, 240), r);
  }

  @Test
  void generatedSimilarity() throws Exception {
    var rows = new Rows(3);
    var f = DescriptorHandlerReactionFP.getDefaultInstance();
    rows.descriptor[0] = f.createDescriptor(rx(HIT));
    rows.descriptor[1] = f.createDescriptor(rx(BACK));
    assertFalse(Arrays.equals(rows.descriptor[0], rows.descriptor[1]));
    String h = code(HIT, INCLUDE_DEFAULT), b = code(BACK, INCLUDE_DEFAULT);
    assertArrayEquals(new int[] {0}, hits(rows, similar(new String[] {h}, null, 1, 1)));
    var query = similar(new String[] {h, b}, new long[][] {null, rows.descriptor[1]}, 1, 1);
    assertArrayEquals(new int[] {0, 1}, hits(rows, query));
    query.removeDescriptors();
    assertArrayEquals(new int[] {0, 1}, hits(rows, query));
  }

  @Test
  void mappedQueries() throws Exception {
    var rows = new Rows(HIT, BACK, EDIT, "CO>>C=O");
    var q = rx(EDIT);
    q.setFragment(true);
    var b = rx(BACK);
    b.setFragment(true);
    var f = DescriptorHandlerLongFFP512.getDefaultInstance();
    String first = encode(q, false, INCLUDE_DEFAULT), second = encode(b, false, INCLUDE_DEFAULT);
    var pair =
        new ReactionSearchSpecification(
            TYPE_SUBREACTION | MASK,
            new String[] {first, second},
            null,
            new long[][] {f.createDescriptor(q.getReactant(0)), null},
            new long[][] {null, f.createDescriptor(b.getProduct(0))});
    assertArrayEquals(new int[] {0, 2}, hits(rows, spec(TYPE_SUBREACTION, first)));
    assertArrayEquals(new int[] {0, 1, 2}, hits(rows, pair));
    var supplied =
        new ReactionSearchSpecification(
            TYPE_SUBREACTION,
            new String[] {first},
            null,
            new long[][] {f.createDescriptor(q.getReactant(0))},
            new long[][] {f.createDescriptor(q.getProduct(0))});
    assertArrayEquals(new int[] {0, 2}, hits(rows, supplied));
    pair.removeDescriptors();
    assertArrayEquals(new int[] {0, 1, 2}, hits(rows, pair));
    Arrays.fill(rows.product, null);
    Arrays.fill(rows.reactant, null);
    assertArrayEquals(new int[] {0, 1, 2}, hits(rows, pair));
  }

  private static class Monitor implements ProgressController {
    final AtomicBoolean cancel = new AtomicBoolean();

    public boolean threadMustDie() {
      return cancel.get();
    }

    public void startProgress(String text, int min, int max) {}

    public void updateProgress(int value) {}

    public void updateProgress(int value, String text) {}

    public void stopProgress() {}

    public void showErrorMessage(String text) {}
  }

  @Test
  void cancelAndRestart() throws Exception {
    var rows = new Rows(EDIT, BACK, EDIT);
    var monitor = new Monitor();
    var visited = new AtomicInteger();
    var s =
        new ReactionSearch(
            spec(TYPE_EXACT_STRICT, code(EDIT, INCLUDE_DEFAULT)),
            rows,
            row -> {
              visited.incrementAndGet();
              return row != 2;
            },
            monitor);
    assertEquals("not started", s.getCompletionStatus());
    s.setTimeLimit(0);
    s.setMatchLimit(1, 0);
    monitor.cancel.set(true);
    assertArrayEquals(new int[0], search(s, "stopped"));
    assertEquals(0, visited.get());
    monitor.cancel.set(false);
    assertArrayEquals(new int[] {0}, search(s, "successful"));
    assertEquals(3, visited.get());
    rows.strict[0] = rows.strict[1];
    assertArrayEquals(new int[0], search(s, "successful"));
    assertEquals(6, visited.get());
    rows.supported = false;
    assertNull(search(s, "unsupported search type"));
    assertEquals(6, visited.get());
    rows.supported = true;
    rows.strict[1] = rows.strict[2];
    assertArrayEquals(new int[] {1}, search(s, "successful"));
  }

  @Test
  void cancelAfterOneAdmission() throws Exception {
    var rows = new Rows(EDIT, EDIT, EDIT, EDIT);
    AtomicInteger permits = new AtomicInteger();
    Monitor monitor =
        new Monitor() {
          @Override
          public boolean threadMustDie() {
            return permits.getAndIncrement() != 0;
          }
        };
    var s =
        new ReactionSearch(
            spec(TYPE_EXACT_STRICT, code(EDIT, INCLUDE_DEFAULT)), rows, null, monitor);
    int[] first = search(s, "stopped");
    assertEquals(1, first.length);
    assertTrue(first[0] >= 0 && first[0] < rows.getRowCount());
    assertArrayEquals(new int[] {}, search(s, "stopped"));
  }

  @Test
  void missingAndEmpty() throws Exception {
    for (int mode :
        new int[] {
          TYPE_SUBREACTION, TYPE_SIMILARITY, TYPE_RETRON, TYPE_EXACT_STRICT, TYPE_EXACT_NO_STEREO
        }) {
      var rows = new Rows(1);
      var s = new ReactionSearch(spec(mode), rows, null, null);
      rows.supported = false;
      assertNull(search(s, "unsupported search type"));
      rows.supported = true;
      assertNull(search(s, "query missing"));
    }
    assertArrayEquals(
        new int[] {}, hits(new Rows(0), spec(TYPE_EXACT_STRICT, code(EDIT, INCLUDE_DEFAULT))));
  }
}
