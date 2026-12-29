import static com.actelion.research.chem.reaction.ReactionEncoder.*;
import static com.actelion.research.chem.reaction.ReactionSearchSpecification.*;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.*;
import com.actelion.research.chem.reaction.*;
import java.lang.management.*;
import java.lang.reflect.Proxy;
import java.util.*;
import java.util.concurrent.*;
import java.util.concurrent.atomic.*;
import org.junit.jupiter.api.Test;

class ReactionSearchBoundaryTest {
  private static final boolean PIN = true;
  private static final String FORM = "C[CH2:7][OH:5]>>[O:5]=[CH:7]C";
  private static final String LOSS = "[O:5]=[CH:7]C>>C[CH2:7][OH:5]";

  private static Reaction read(String text) throws Exception {
    return new SmilesParser(SmilesParser.MODE_SINGLE_DOT_SEPARATOR).parseReaction(text);
  }

  private static long key(String code) {
    long sum = 0;
    for (String token : code.split(MOLECULE_DELIMITER_STRING))
      sum += CanonizerUtil.StrongHasher.hash(token);
    return sum;
  }

  private static class Source implements ReactionSearchDataSource {
    final String[][] fields;
    final long[][] left, right, fp;
    final long[] strict;
    boolean keyOnly, supported = true;

    Source(Reaction... data) {
      fields = new String[data.length][];
      strict = new long[data.length];
      left = new long[data.length][];
      right = new long[data.length][];
      fp = new long[data.length][];
      var filter = DescriptorHandlerLongFFP512.getDefaultInstance();
      for (int i = 0; i < data.length; i++) {
        Reaction rxn = data[i];
        fields[i] = encode(rxn, false);
        strict[i] = key(fields[i][0]);
        if (rxn.getReactants() == 1 && rxn.getProducts() == 1) {
          left[i] = filter.createDescriptor(rxn.getReactant(0));
          right[i] = filter.createDescriptor(rxn.getProduct(0));
          fp[i] = DescriptorHandlerReactionFP.getDefaultInstance().createDescriptor(rxn);
        }
      }
    }

    private byte[] field(int i, int col) {
      return keyOnly || fields[i][col] == null ? null : fields[i][col].getBytes(UTF_8);
    }

    public boolean isSupportedSearchType(ReactionSearchSpecification q) {
      return supported && (!keyOnly || q.isExactSearch()) && !q.isNoStereoSearch();
    }

    public int getRowCount() { return fields.length; }
    public long[] getReactionDescriptor(int i) { return fp[i]; }
    public long[] getMergedReactantDescriptor(int i) { return left[i]; }
    public long[] getMergedProductDescriptor(int i) { return right[i]; }
    public byte[] getReactionCode(int i) { return field(i, 0); }
    public byte[] getMapping(int i) { return field(i, 1); }
    public byte[] getCoordinates(int i) { return field(i, 2); }
    public long getExactHash(int i) { return strict[i]; }
    public long getNoStereoHash(int i) { return SEARCH_TYPE_NOT_SUPPORTED; }
  }

  private static ReactionSearchSpecification exact(Reaction... data) {
    var queries = Arrays.stream(data).map(r -> encode(r, false, INCLUDE_DEFAULT)).toArray(String[]::new);
    return new ReactionSearchSpecification(TYPE_EXACT_STRICT, queries, null, null, null);
  }

  private static int[] hits(ReactionSearch search) {
    int[] out = search.start();
    assertEquals("successful", search.getCompletionStatus());
    Arrays.sort(out);
    return out;
  }

  @Test
  void dataSourceContract() throws Exception {
    Reaction form = read(FORM);
    ReactionSearchDataSource source = new Source(form, read(LOSS));
    assertEquals(2, source.getRowCount());
    assertTrue(source.isSupportedSearchType(exact(form)));
    assertFalse(source.isSupportedSearchType(new ReactionSearchSpecification(
        TYPE_EXACT_NO_STEREO, new String[] {encode(form, false, INCLUDE_DEFAULT)}, null, null, null)));
    assertEquals(ReactionSearchDataSource.SEARCH_TYPE_NOT_SUPPORTED, source.getNoStereoHash(0));
    assertNotEquals(source.getExactHash(0), source.getExactHash(1));
    assertArrayEquals(source.getMergedProductDescriptor(0), source.getMergedReactantDescriptor(1));
    assertArrayEquals(source.getMergedReactantDescriptor(0), source.getMergedProductDescriptor(1));
    assertFalse(Arrays.equals(source.getReactionDescriptor(0), source.getReactionDescriptor(1)));
    for (int i = 0; i < source.getRowCount(); i++) {
      var split = decodeMolecules(source.getReactionCode(i), source.getCoordinates(i),
          source.getMapping(i), true, true);
      assertEquals(2, split.length);
      for (int j = 0; j < 2; j++) {
        var m = split[j];
        assertEquals(3, m.getAllAtoms());
        int oxygen = -1, carbon = -1;
        for (int a = 0; a < 3; a++) {
          if (m.getAtomMapNo(a) == 5) oxygen = a;
          if (m.getAtomMapNo(a) == 7) carbon = a;
        }
        assertEquals(8, m.getAtomicNo(oxygen));
        assertEquals(6, m.getAtomicNo(carbon));
        m.ensureHelperArrays(Molecule.cHelperNeighbours);
        assertEquals(i == j ? 1 : 2, m.getBondOrder(m.getBond(carbon, oxygen)));
      }
    }
  }

  @Test
  void limitChannels() throws Exception {
    var rows = new Source(read(FORM), read(LOSS), read(FORM), read(FORM), read(LOSS), read(FORM));
    var fragment = new SmilesParser().parseMolecule("C=O");
    fragment.setFragment(true);
    var transformation = read("[CH3:1][OH:2]>>[CH2:1]=[O:2]");
    transformation.setFragment(true);
    var product = new ReactionSearchSpecification(new String[] {fragment.getIDCode()}, null);
    var sub = new ReactionSearchSpecification(TYPE_SUBREACTION,
        new String[] {encode(transformation, false, INCLUDE_DEFAULT)}, null, null, null);
    var similar = new ReactionSearchSpecification(TYPE_SIMILARITY,
        new String[] {encode(read(FORM), false, INCLUDE_DEFAULT)}, null, null, null, 1, 1);
    for (var spec : List.of(exact(read(FORM)), similar, product, sub)) {
      assertNull(spec.validate());
      boolean graph = spec.isRetronSearch() || spec.isSubreactionSearch();
      var visits = new AtomicIntegerArray(rows.getRowCount());
      var search = new ReactionSearch(spec, rows, row -> {
        visits.incrementAndGet(row);
        return row != 3;
      }, null);
      for (int cap : new int[] {3, 4, 0}) {
        search.setMatchLimit(graph ? cap : 1, graph ? 1 : cap);
        search.setTimeLimit(0);
        assertArrayEquals(new int[] {0, 2, 5}, hits(search));
      }
      for (int i = 0; i < rows.getRowCount(); i++) assertEquals(3, visits.get(i));
    }
  }

  // Four constitutional isomers of C3H6O. Allyl alcohol and propanal exchange sides.
  private static Reaction sides(boolean exchanged, boolean reversed) {
    String a = exchanged ? "CCC=O" : "C=CCO";
    String b = exchanged ? "C=CCO" : "CCC=O";
    var p = new SmilesParser();
    var r = new Reaction();
    r.addReactant(p.parseMolecule("CC1CO1"));
    r.addReactant(p.parseMolecule(a), reversed ? 1 : 0);
    r.addProduct(p.parseMolecule("CC(C)=O"));
    r.addProduct(p.parseMolecule(b), reversed ? 1 : 0);
    return r;
  }

  @Test
  void strictSides() {
    var rows = new Source(sides(false, false), sides(true, false), sides(false, true), sides(true, true));
    assertFalse(Arrays.equals(rows.getReactionCode(0), rows.getReactionCode(1)));
    assertEquals(rows.getExactHash(0), rows.getExactHash(1));
    for (boolean exchanged : new boolean[] {false, true}) {
      int[] correct = exchanged ? new int[] {1, 3} : new int[] {0, 2};
      var q = exact(sides(exchanged, true));
      assertNull(q.validate());
      assertArrayEquals(PIN ? new int[] {0, 1, 2, 3} : correct,
          hits(new ReactionSearch(q, rows, null, null)));
    }
    var both = exact(sides(true, false), sides(false, false));
    assertArrayEquals(new int[] {0, 1, 2, 3}, hits(new ReactionSearch(both, rows, null, null)));
  }

  @Test
  void keyOnlyAndUnsupported() throws Exception {
    var rows = new Source(sides(false, true), read(FORM), sides(true, true), read(LOSS));
    // Keep canonical keys but supply the original participant order, with metadata.
    for (int row : new int[] {0, 2}) {
      String[] sides = rows.fields[row][0].split("!");
      for (int k = 0; k < 2; k++) {
        String[] pair = sides[k].split(" ");
        sides[k] = pair[1] + " " + pair[0];
      }
      rows.fields[row][0] = String.join("!", sides) + "#";
    }
    assertArrayEquals(new int[] {0, 2}, hits(new ReactionSearch(
        exact(sides(false, false), sides(true, false)), rows, null, null)));
    rows.keyOnly = true;
    assertNull(rows.getReactionCode(0));
    var search = new ReactionSearch(exact(sides(false, false)), rows, null, null);
    // The source supplies only a candidate key. Both rows are indistinguishable.
    assertArrayEquals(new int[] {0, 2}, hits(search));
    rows.supported = false;
    assertNull(search.start());
    assertEquals("unsupported search type", search.getCompletionStatus());
    rows.supported = true;
    assertArrayEquals(new int[] {0, 2}, hits(search));
    assertArrayEquals(new int[] {3}, hits(new ReactionSearch(exact(read(LOSS)), rows, null, null)));
  }

  private static StructureSearchDataSource oneStructure() {
    var type = StructureSearchDataSource.class;
    return type.cast(Proxy.newProxyInstance(type.getClassLoader(), new Class<?>[] {type}, (p, m, a) ->
        switch (m.getName()) {
          case "getRowCount" -> 1;
          case "isSupportedSearchType" -> true;
          default -> throw new AssertionError(m);
        }));
  }

  private record Outcome(int[] result, String status, boolean interrupted, boolean retried) {}

  private static Outcome join(boolean reaction, boolean interrupt) throws Exception {
    var task = new FutureTask<Outcome>(() -> {
      var caller = Thread.currentThread();
      var returned = new AtomicBoolean();
      var worker = new AtomicReference<Thread>();
      var retried = new AtomicBoolean();
      var timeout = new AtomicBoolean();
      var mx = ManagementFactory.getThreadMXBean();
      StructureSearchController controller = row -> {
        worker.set(Thread.currentThread());
        if (!interrupt) return true;
        // Interrupt only the join on this exact live worker. End the callback
        // after either a fresh wait on this worker or an early return.
        var deadline = System.nanoTime() + TimeUnit.SECONDS.toNanos(10);
        long first = -1;
        while (!returned.get()) {
          if (System.nanoTime() > deadline) {
            timeout.set(true);
            break;
          }
          ThreadInfo info = mx.getThreadInfo(caller.threadId());
          if (info == null || info.getThreadState() != Thread.State.WAITING
              || info.getLockInfo() == null
              || info.getLockInfo().getIdentityHashCode() != System.identityHashCode(worker.get()))
            continue;
          if (first == -1) {
            first = interruptWait(mx, caller, worker.get());
            continue;
          } else if (info.getWaitedCount() > first && !returned.get()) {
            retried.set(true);
            break;
          }
        }
        return true;
      };
      Outcome result;
      try {
        if (reaction) {
          var search = new ReactionSearch(exact(read(FORM)), new Source(read(FORM)), controller, null);
          var rows = search.start();
          result = new Outcome(rows, search.getCompletionStatus(), Thread.interrupted(), retried.get());
        } else {
          var search = new StructureSearch(new StructureSearchSpecification(
              StructureSearchSpecification.TYPE_NO_STRUCTURE, null, null, null, 0),
              oneStructure(), controller, null, null);
          var rows = search.start();
          result = new Outcome(rows, search.getCompletionStatus(), Thread.interrupted(), retried.get());
        }
      } finally {
        returned.set(true);
      }
      worker.get().join();
      assertFalse(timeout.get(), "worker did not observe the join");
      return result;
    });
    var caller = new Thread(task, "Search join probe");
    caller.start();
    return task.get(30, TimeUnit.SECONDS);
  }

  @Test
  void interruptedWait() throws Exception {
    for (boolean reaction : new boolean[] {true, false}) {
      var answer = join(reaction, true);
      assertEquals("successful", answer.status());
      assertEquals(!PIN, answer.retried());
      assertEquals(!PIN, answer.interrupted());
      assertArrayEquals(PIN ? new int[0] : new int[] {0}, answer.result());
    }
  }

  @Test
  void ordinaryWait() throws Exception {
    for (boolean reaction : new boolean[] {true, false}) {
      var answer = join(reaction, false);
      assertEquals("successful", answer.status());
      assertFalse(answer.interrupted());
      assertArrayEquals(new int[] {0}, answer.result());
    }
  }

  private static long interruptWait(ThreadMXBean mx, Thread caller, Thread worker) {
    // WAITING can be visible before the first wait is counted.
    // Snapshot after wait() releases the monitor and before the caller can reacquire it.
    synchronized (worker) {
      long count = mx.getThreadInfo(caller.threadId()).getWaitedCount();
      caller.interrupt();
      return count;
    }
  }
}
