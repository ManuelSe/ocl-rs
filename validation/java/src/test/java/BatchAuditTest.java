import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.descriptor.DescriptorHandlerLongFFP512;
import java.util.*;
import java.util.concurrent.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.Timeout;

@Timeout(30)
class BatchAuditTest {
  enum Status {
    OK,
    MISSING,
    REJECTED,
    VALENCE
  }

  record Input(int id, String smiles, Status expected, int atoms, int bonds) {
    Input(int id, String smiles, int atoms, int bonds) {
      this(id, smiles, Status.OK, atoms, bonds);
    }

    Input(int id, String smiles, Status failure) {
      this(id, smiles, failure, -1, -1);
    }
  }

  record Payload(String idcode, int atoms, int bonds, List<Long> words) {}

  record Row(int id, Status status, Payload payload) {}

  private static final List<Input> INPUTS =
      List.of(
          new Input(41, "CCO", 3, 2),
          new Input(7, "C1CC", Status.REJECTED),
          new Input(59, "C1CC1", 3, 3),
          new Input(10, "N[C@H](F)Cl", 4, 3),
          new Input(18, "N[C@@H](F)Cl", 4, 3),
          new Input(123, null, Status.MISSING),
          new Input(9, "[Cl-].[Na+]", 2, 0),
          new Input(88, "C", 1, 0),
          new Input(11, "[13CH3", Status.REJECTED),
          new Input(97, "[13CH3]CO", 3, 2),
          new Input(4, "CCOc1ccccc1", 9, 9),
          new Input(38, "FC(F)(F)(F)F", Status.VALENCE),
          new Input(16, "FC(F)(F)F", 5, 4),
          new Input(5, "c1ccccc1OCC", 9, 9),
          new Input(92, "CCO", 3, 2),
          new Input(31, "[2H]O", 2, 1),
          new Input(20, "CC)", Status.REJECTED),
          new Input(1, "OCC", 3, 2),
          new Input(45, "C1CC", Status.REJECTED));

  private static SmilesParser parser() {
    return new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES | SmilesParser.MODE_NO_STACKTRACES);
  }

  private static Row evaluate(Input input, SmilesParser parser, DescriptorHandlerLongFFP512 handler)
      throws Exception {
    if (input.smiles == null) return new Row(input.id, Status.MISSING, null);
    parser.setRandomSeed(0x5eed0000L + input.id);
    var m = parser.parseMolecule(input.smiles);
    if (m == null) return new Row(input.id, Status.REJECTED, null);
    m.ensureHelperArrays(Molecule.cHelperCIP);
    try {
      m.validate();
    } catch (Exception e) {
      if (!"atom valence exceeded".equals(e.getMessage())) throw e;
      return new Row(input.id, Status.VALENCE, null);
    }
    String idcode = m.getIDCode();
    long[] bits = handler.createDescriptor(m);
    assertFalse(handler.calculationFailed(bits));
    var payload =
        new Payload(idcode, m.getAllAtoms(), m.getAllBonds(), Arrays.stream(bits).boxed().toList());
    return new Row(input.id, Status.OK, payload);
  }

  private static List<Row> scalar(List<Input> inputs) throws Exception {
    List<Row> rows = new ArrayList<>();
    for (Input input : inputs)
      rows.add(evaluate(input, parser(), new DescriptorHandlerLongFFP512()));
    return List.copyOf(rows);
  }

  private static void checkRows(List<Input> inputs, List<Row> actual) {
    assertEquals(inputs.size(), actual.size());
    Set<Integer> ids = new HashSet<>();
    for (int i = 0; i < inputs.size(); i++) {
      var input = inputs.get(i);
      var row = actual.get(i);
      assertTrue(ids.add(row.id), "duplicate row " + row.id);
      assertEquals(input.id, row.id);
      assertEquals(input.expected, row.status, "row " + row.id);
      if (row.status == Status.OK) {
        assertNotNull(row.payload);
        assertFalse(row.payload.idcode.isBlank());
        assertEquals(input.atoms, row.payload.atoms);
        assertEquals(input.bonds, row.payload.bonds);
        assertEquals(8, row.payload.words.size());
      } else assertNull(row.payload);
    }
  }

  private static void compare(List<Input> inputs, List<Row> expected, List<Row> actual) {
    checkRows(inputs, actual);
    assertEquals(expected, actual);
  }

  private static <T> T await(Future<T> future, long deadline)
      throws InterruptedException, ExecutionException, TimeoutException {
    try {
      long remaining = deadline - System.nanoTime();
      if (remaining <= 0) throw new TimeoutException("batch deadline elapsed");
      return future.get(remaining, TimeUnit.NANOSECONDS);
    } catch (TimeoutException e) {
      future.cancel(true);
      throw e;
    }
  }

  private static ExecutorService pool(int workers) {
    return Executors.newFixedThreadPool(workers, Thread.ofPlatform().daemon().factory());
  }

  private static void stop(ExecutorService pool) throws InterruptedException {
    pool.shutdownNow();
    assertTrue(pool.awaitTermination(5, TimeUnit.SECONDS), "worker failed to terminate");
  }

  private static List<Row> batch(List<Input> inputs, int workers, int width, long schedule)
      throws Exception {
    if (width < 1 || width > 32 || workers < 1 || workers > 4) throw new IllegalArgumentException();
    Set<Integer> seen = new HashSet<>();
    for (var input : inputs)
      if (!seen.add(input.id)) throw new IllegalArgumentException("duplicate ID");
    List<Integer> offsets = new ArrayList<>();
    for (int i = 0; i < inputs.size(); i += width) offsets.add(i);
    Collections.shuffle(offsets, new Random(schedule));
    var pool = pool(workers);
    long deadline = System.nanoTime() + TimeUnit.SECONDS.toNanos(10);
    Row[] rows = new Row[inputs.size()];
    try {
      // One window at a time keeps at most workers chunks in flight.
      for (int window = 0; window < offsets.size(); window += workers) {
        List<Future<List<Row>>> pending = new ArrayList<>();
        for (int i = window; i < Math.min(window + workers, offsets.size()); i++) {
          int start = offsets.get(i);
          var chunk = inputs.subList(start, Math.min(start + width, inputs.size()));
          pending.add(
              pool.submit(
                  () -> {
                    var parser = parser();
                    var handler = new DescriptorHandlerLongFFP512();
                    List<Row> result = new ArrayList<>();
                    for (Input input : chunk) result.add(evaluate(input, parser, handler));
                    return result;
                  }));
        }
        for (int i = 0; i < pending.size(); i++) {
          int start = offsets.get(window + i);
          var result = await(pending.get(i), deadline);
          for (int j = 0; j < result.size(); j++) rows[start + j] = result.get(j);
        }
      }
      return List.of(rows);
    } finally {
      stop(pool);
    }
  }

  @Test
  void scalarControls() throws Exception {
    var rows = scalar(INPUTS);
    checkRows(INPUTS, rows);
    Map<Integer, Payload> byId = new HashMap<>();
    for (Row row : rows) if (row.status == Status.OK) byId.put(row.id, row.payload);
    assertEquals(13, byId.size());
    assertEquals(byId.get(41), byId.get(1));
    assertEquals(byId.get(41), byId.get(92));
    assertEquals(byId.get(4), byId.get(5));
    assertNotEquals(byId.get(10).idcode, byId.get(18).idcode);
    assertNotEquals(byId.get(41).idcode, byId.get(97).idcode);
    assertEquals(Collections.nCopies(8, 0L), byId.get(88).words);
    assertNotEquals(byId.get(88).words, byId.get(41).words);
  }

  @Test
  void shuffledSchedules() throws Exception {
    var expected = scalar(INPUTS);
    for (int workers : new int[] {1, 2, 4})
      for (int width : new int[] {1, 3, 8, 32})
        for (long seed : new long[] {17, 91})
          compare(INPUTS, expected, batch(INPUTS, workers, width, seed));
  }

  @Test
  void retryAndReorder() throws Exception {
    var inputs = new ArrayList<>(INPUTS);
    var expected = new ArrayList<>(scalar(INPUTS));
    Collections.reverse(inputs);
    Collections.reverse(expected);
    compare(inputs, expected, batch(inputs, 3, 4, 22));
    for (int i : new int[] {0, 1, 7, 11, 13, 18}) {
      var retry = List.of(inputs.get(i));
      compare(retry, List.of(expected.get(i)), batch(retry, 1, 1, 9));
    }
    assertEquals(List.of(), batch(List.of(), 2, 3, 17));
    assertThrows(IllegalArgumentException.class, () -> batch(INPUTS, 5, 1, 17));
    assertThrows(IllegalArgumentException.class, () -> batch(INPUTS, 1, 0, 17));
    var duplicate = new Input(41, "O", 1, 0);
    assertThrows(
        IllegalArgumentException.class,
        () -> batch(List.of(INPUTS.getFirst(), duplicate), 1, 1, 17));
  }

  @Test
  void poisonedResults() throws Exception {
    var expected = scalar(INPUTS);
    for (int change = 0; change < 8; change++) {
      var bad = new ArrayList<>(expected);
      var first = expected.getFirst();
      var p = first.payload;
      switch (change) {
        case 0 -> bad.removeLast();
        case 1 -> bad.set(14, first); // Same structure, wrong ID.
        case 2 -> Collections.swap(bad, 1, 18); // Even two equal errors must stay aligned.
        case 3 -> bad.set(1, new Row(7, Status.VALENCE, null));
        case 4 -> bad.set(1, new Row(7, Status.REJECTED, expected.get(7).payload));
        case 5 ->
            bad.set(
                0,
                new Row(
                    first.id,
                    Status.OK,
                    new Payload(p.idcode, p.atoms, p.bonds, p.words.subList(0, 7))));
        case 6 -> {
          // A different stereoisomer may have the same graph size and fingerprint.
          var draw = expected.get(3);
          var opposite = expected.get(4).payload;
          bad.set(
              3,
              new Row(
                  draw.id,
                  Status.OK,
                  new Payload(
                      opposite.idcode,
                      draw.payload.atoms,
                      draw.payload.bonds,
                      draw.payload.words)));
        }
        case 7 -> {
          var words = new ArrayList<>(p.words);
          words.set(0, words.getFirst() ^ Long.MIN_VALUE);
          bad.set(0, new Row(first.id, Status.OK, new Payload(p.idcode, p.atoms, p.bonds, words)));
        }
      }
      assertThrows(AssertionError.class, () -> compare(INPUTS, expected, bad), "change " + change);
    }
  }

  @Test
  void deadlineCancellation() throws Exception {
    var input = INPUTS.getFirst();
    var started = new CountDownLatch(1);
    var hold = new CountDownLatch(1);
    var interrupted = new CountDownLatch(1);
    var pool = pool(1);
    try {
      var slow =
          pool.submit(
              () -> {
                var result = evaluate(input, parser(), new DescriptorHandlerLongFFP512());
                started.countDown();
                try {
                  assertTrue(hold.await(15, TimeUnit.SECONDS));
                } catch (InterruptedException e) {
                  interrupted.countDown();
                  throw e;
                }
                return result;
              });
      assertTrue(started.await(10, TimeUnit.SECONDS));
      assertThrows(
          TimeoutException.class,
          () -> await(slow, System.nanoTime() + TimeUnit.MILLISECONDS.toNanos(10)));
      assertTrue(slow.isCancelled());
      assertTrue(interrupted.await(5, TimeUnit.SECONDS));
      assertThrows(
          TimeoutException.class,
          () -> await(CompletableFuture.completedFuture(input), System.nanoTime()));
      var failure =
          pool.submit(
              () -> {
                throw new IllegalStateException("worker control");
              });
      var error =
          assertThrows(
              ExecutionException.class,
              () -> await(failure, System.nanoTime() + TimeUnit.SECONDS.toNanos(5)));
      assertInstanceOf(IllegalStateException.class, error.getCause());
      var retry = pool.submit(() -> evaluate(input, parser(), new DescriptorHandlerLongFFP512()));
      assertEquals(
          scalar(List.of(input)).getFirst(),
          await(retry, System.nanoTime() + TimeUnit.SECONDS.toNanos(5)));
    } finally {
      hold.countDown();
      stop(pool);
    }
  }
}
