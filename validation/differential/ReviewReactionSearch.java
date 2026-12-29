import static com.actelion.research.chem.reaction.ReactionSearchSpecification.*;
import static java.nio.charset.StandardCharsets.UTF_8;

import com.actelion.research.calc.ProgressController;
import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.DescriptorHandlerLongFFP512;
import com.actelion.research.chem.reaction.*;
import java.util.*;
import java.util.concurrent.*;
import java.util.concurrent.atomic.*;

public class ReviewReactionSearch {
  enum Test {
    FULL,
    LEFT_MISSING,
    RIGHT_MISSING,
    BOTH_MISSING,
    STABLE_ZERO,
    LOSS_ZERO,
    SWAPPED_ZERO,
    STRICT,
    BARE,
    NO_STEREO
  }

  static final String FORM = "CCO>>CC=O";
  static final String STABLE = "CCC=O>>CC(C)=O";
  static final String LOSS = "CC=O>>CCO";
  static final String SIDES = "CC1CO1.C=CCO>>CC(C)=O.CCC=O";
  static final String SWAPPED = "CC1CO1.CCC=O>>CC(C)=O.C=CCO";
  static final int N = 2048;

  static Reaction reaction(String s) throws Exception {
    var parser = new SmilesParser(SmilesParser.MODE_SINGLE_DOT_SEPARATOR);
    parser.setRandomSeed(349);
    return parser.parseReaction(s);
  }

  static class Source implements ReactionSearchDataSource, ProgressController {
    final String[][] codes = new String[2][];
    final long[][] left = new long[2][], right = new long[2][];
    final long[] keys = new long[2];
    final Thread[] workers = new Thread[2];
    final CountDownLatch both = new CountDownLatch(2);
    final AtomicIntegerArray visits = new AtomicIntegerArray(N);
    final Queue<Integer> samples = new ConcurrentLinkedQueue<>();
    final Queue<String> errors = new ConcurrentLinkedQueue<>();
    final String[] running = new String[2];
    final ReactionSearch search;
    final int leader;
    volatile int maximum = -1;

    Source(Test which, int limit, int leader) throws Exception {
      this.leader = leader;
      boolean retron =
          switch (which) {
            case SWAPPED_ZERO, STRICT, BARE, NO_STEREO -> false;
            default -> true;
          };
      String target = which == Test.SWAPPED_ZERO ? SIDES : FORM;
      var fp = DescriptorHandlerLongFFP512.getDefaultInstance();
      for (int row = 0; row < 2; row++) {
        String s =
            (row == 1)
                ? target
                : switch (which) {
                  case SWAPPED_ZERO -> SWAPPED;
                  case STABLE_ZERO -> STABLE;
                  case LOSS_ZERO -> LOSS;
                  default -> FORM;
                };
        var r = reaction(s);
        codes[row] = ReactionEncoder.encode(r, false);
        for (String token : codes[row][0].split(ReactionEncoder.MOLECULE_DELIMITER_STRING))
          keys[row] += CanonizerUtil.StrongHasher.hash(token);
        if (!retron) continue;
        if (which != Test.LEFT_MISSING && which != Test.BOTH_MISSING && which != Test.STABLE_ZERO)
          left[row] = fp.createDescriptor(r.getReactant(0));
        if (which != Test.RIGHT_MISSING && which != Test.BOTH_MISSING && which != Test.LOSS_ZERO)
          right[row] = fp.createDescriptor(r.getProduct(0));
      }
      ReactionSearchSpecification query;
      if (retron) {
        var carbonyl = new SmilesParser().parseMolecule("C=O");
        carbonyl.setFragment(true);
        query = new ReactionSearchSpecification(new String[] {carbonyl.getIDCode()}, null);
      } else {
        int mode =
            which == Test.STRICT || which == Test.SWAPPED_ZERO
                ? ReactionEncoder.INCLUDE_DEFAULT
                : ReactionEncoder.INCLUDE_RXN_CODE_ONLY;
        String code = ReactionEncoder.encode(reaction(target), false, mode);
        query =
            new ReactionSearchSpecification(
                which == Test.NO_STEREO ? TYPE_EXACT_NO_STEREO : TYPE_EXACT_STRICT,
                new String[] {code},
                null,
                null,
                null);
      }
      search =
          new ReactionSearch(
              query,
              this,
              row -> {
                visits.incrementAndGet(row);
                return row <= 2;
              },
              this);
      search.setMatchLimit(retron ? limit : 1, retron ? 1 : limit);
      search.setTimeLimit(0);
    }

    // Both workers have passed any initial limit check. One row stays inside
    // its source callback until the designated leader has terminated.
    void waitForPeer(int row) {
      if (row > 1) return;
      workers[row] = Thread.currentThread();
      try {
        running[row] = search.getCompletionStatus();
      } catch (ArrayIndexOutOfBoundsException e) {
        running[row] = "out-of-range";
      }
      both.countDown();
      try {
        if (!both.await(8, TimeUnit.SECONDS)) throw new AssertionError("peer missing");
        if (row != leader) {
          workers[leader].join(8000);
          if (workers[leader].isAlive()) throw new AssertionError("leader did not finish");
        }
      } catch (InterruptedException | AssertionError e) {
        errors.add(e.toString());
      }
    }

    public long getExactHash(int row) {
      waitForPeer(row);
      return row == 2 ? SEARCH_TYPE_NOT_SUPPORTED : keys[row];
    }

    public long getNoStereoHash(int row) {
      return getExactHash(row);
    }

    public long[] getMergedProductDescriptor(int row) {
      waitForPeer(row);
      return row == 2 ? null : right[row];
    }

    public long[] getMergedReactantDescriptor(int row) {
      return row == 2 ? null : left[row];
    }

    public long[] getReactionDescriptor(int row) {
      return null;
    }

    public byte[] getReactionCode(int row) {
      return row == 2 ? null : codes[row][0].getBytes(UTF_8);
    }

    public byte[] getCoordinates(int row) {
      return null;
    }

    public byte[] getMapping(int row) {
      return null;
    }

    public int getRowCount() {
      return N;
    }

    public boolean isSupportedSearchType(ReactionSearchSpecification q) {
      return q.isRetronSearch() || q.isExactSearch() || q.isNoStereoSearch();
    }

    public boolean threadMustDie() {
      return false;
    }

    public void startProgress(String s, int min, int max) {
      if (min != 0) errors.add("minimum");
      maximum = max;
    }

    public void updateProgress(int n) {
      samples.add(n);
    }

    public void updateProgress(int n, String s) {
      updateProgress(n);
    }

    public void stopProgress() {}

    public void showErrorMessage(String s) {
      errors.add(s);
    }
  }

  // Read the status from a progress listener exactly as a display would.
  // The private group records worker termination without a global exception handler.
  static boolean display() throws Exception {
    var labels = new ConcurrentLinkedQueue<String>();
    var failures = new ConcurrentLinkedQueue<String>();
    var group =
        new ThreadGroup("local search monitor") {
          @Override
          public void uncaughtException(Thread worker, Throwable t) {
            failures.add(t.getClass().getSimpleName());
          }
        };
    var source =
        new Source(Test.FULL, 0, 0) {
          @Override
          public void updateProgress(int n) {
            super.updateProgress(n);
            labels.add(search.getCompletionStatus());
          }
        };
    var result = new AtomicReference<int[]>();
    var caller = new Thread(group, () -> result.set(source.search.start()), "local caller");
    caller.start();
    caller.join(20000);
    if (caller.isAlive() || result.get() == null || !source.errors.isEmpty())
      throw new AssertionError(source.errors);
    int[] rows = result.get();
    Arrays.sort(rows);
    String status = source.search.getCompletionStatus();
    System.err.println(
        "display rows="
            + Arrays.toString(rows)
            + " status="
            + status
            + " labels="
            + labels
            + " errors="
            + failures);
    return failures.isEmpty()
        && new ArrayList<>(labels).equals(List.of("running", "running"))
        && Arrays.equals(rows, new int[] {0, 1})
        && status.equals("successful");
  }

  public static void main(String[] args) throws Exception {
    if (Runtime.getRuntime().availableProcessors() != 2)
      throw new IllegalArgumentException("Use -XX:ActiveProcessorCount=2");
    int bad = 0;
    System.out.println("case\tleader\tlimit\trows\tstatus\tmax\tprogress\tactive\tdifferences");
    for (Test test : Test.values())
      for (int leader : new int[] {0, 1})
        for (int limit : new int[] {0, 1, 2}) {
          var source = new Source(test, limit, leader);
          int[] rows = source.search.start();
          Arrays.sort(rows);
          String status = source.search.getCompletionStatus();
          var samples = source.samples.stream().sorted().toList();
          for (int i = 0; i < N; i++)
            if (source.visits.get(i) != 1) throw new AssertionError("row " + i);
          for (var t : source.workers)
            if (t == null || t.isAlive()) throw new AssertionError("incomplete worker");
          if (!source.errors.isEmpty()) throw new AssertionError(source.errors);
          var differences = new ArrayList<String>();
          boolean bothMatch =
              test != Test.STABLE_ZERO && test != Test.LOSS_ZERO && test != Test.SWAPPED_ZERO;
          boolean surplus = bothMatch && limit == 1;
          int[] expected =
              !bothMatch ? new int[] {1} : surplus ? new int[] {leader} : new int[] {0, 1};
          if (!Arrays.equals(rows, expected)) differences.add("hits");
          if (!status.equals(surplus ? "count limit hit" : "successful"))
            differences.add("terminal");
          if (source.maximum != N || !samples.equals(List.of(1, 1025))) differences.add("progress");
          if (!Arrays.equals(source.running, new String[] {"running", "running"}))
            differences.add("active");
          System.out.printf(
              "%s\t%d\t%d\t%s\t%s\t%d\t%s\t%s\t%s%n",
              test,
              leader,
              limit,
              Arrays.toString(rows),
              status,
              source.maximum,
              samples,
              Arrays.toString(source.running),
              String.join(",", differences));
          if (!differences.isEmpty()) bad++;
        }
    boolean ok = display();
    if (bad > 0 || !ok) throw new AssertionError(bad + " of 60 cases differ, display passed=" + ok);
  }
}
