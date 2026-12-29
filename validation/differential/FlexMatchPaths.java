import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.DescriptorHandlerFlexophore;
import com.actelion.research.chem.descriptor.flexophore.*;
import com.actelion.research.chem.descriptor.flexophore.completegraphmatcher.ObjectiveBlurFlexophoreHardMatchUncovered;
import com.actelion.research.chem.descriptor.flexophore.generator.CreatorMolDistHistViz;
import com.actelion.research.util.graph.complete.SolutionCompleteGraph;
import java.util.*;
import java.util.stream.IntStream;

/** Exercise the candidate fixes together, separately from the pinned observations. */
public class FlexMatchPaths {
  private static final int C = 390, N = 391, O = 392;
  private static final Map<String, Integer> checks = new TreeMap<>(), failures = new TreeMap<>();

  private static void check(String path, boolean valid) {
    checks.merge(path, 1, Integer::sum);
    if (!valid) failures.merge(path, 1, Integer::sum);
  }

  private static MolDistHistViz graph(int bin, int... ids) {
    var g = new MolDistHistViz(ids.length);
    for (int id : ids) {
      var p = new PPNodeViz();
      p.add(id);
      g.addNode(p);
    }
    for (int i = 0; i < ids.length; i++)
      for (int j = 0; j < i; j++) {
        var hist = new byte[80];
        hist[bin] = 100;
        g.setDistHist(j, i, hist);
      }
    g.realize();
    return g;
  }

  private static MolDistHistViz uniform(int n, int bin) {
    int[] ids = new int[n];
    Arrays.fill(ids, O);
    return graph(bin, ids);
  }

  private static SolutionCompleteGraph identity(int n) {
    var s = new SolutionCompleteGraph();
    s.setNodesQuery(n);
    for (byte i = 0; i < n; i++) s.add(i, i);
    return s;
  }

  // Hold one operand fixed, change its counterpart, then restore symmetry by changing
  // the other operand. Each spike has unit overlap with itself and zero with the other.
  private static void replacements() {
    var o = new ObjectiveBlurFlexophoreHardMatchUncovered();
    o.setSlidingWindowDistHistNull();
    for (int n : new int[] {2, 63, 64, 3, 2}) {
      var positive = uniform(n, 3);
      var zero = uniform(n, 0);
      try {
        o.setBase(positive);
        o.setQuery(positive.copy());
      } catch (RuntimeException e) {
        if (n != 64 || !e.getMessage().contains("exceeds limit of 64")) throw e;
        check("capacity", false);
        continue;
      }
      if (n == 64) check("capacity", true);
      var s = identity(n);
      int i = n - 2, j = n - 1;
      check("positive", o.isValidSolution(s) && o.getSimilarity(s) == 1);
      for (boolean queryFirst : new boolean[] {true, false}) {
        var replacement = queryFirst ? zero : positive;
        if (queryFirst) o.setQuery(replacement);
        else o.setBase(replacement);
        check("direct", o.getSimilarityHistogram(i, j, j, i) == 0);
        check("disjoint", !o.isValidSolution(s));
        check("disjointScore", o.getSimilarity(s) == 0);
        if (queryFirst) o.setBase(replacement.copy());
        else o.setQuery(replacement.copy());
        check("direct", o.getSimilarityHistogram(j, i, i, j) == 1);
        check("restored", o.isValidSolution(s));
        check(queryFirst ? "origin" : "positive", o.getSimilarity(s) == 1);
      }
    }
    for (boolean query : new boolean[] {true, false}) {
      boolean refused = false;
      try {
        if (query) o.setQuery(uniform(65, 3));
        else o.setBase(uniform(65, 3));
      } catch (RuntimeException e) {
        if (!e.getMessage().contains("exceeds limit of 64")) throw e;
        refused = true;
      }
      check("oversize", refused);
      try {
        if (query) o.setQuery(graph(1, 6));
        else o.setBase(graph(1, 6));
        throw new AssertionError("invalid type accepted");
      } catch (RuntimeException e) {
        if (!e.getMessage().contains("(6)")) throw e;
        check("diagnostic", e.getMessage().startsWith(query ? "Query" : "Base"));
      }
      o.setQuery(graph(1, C));
      o.setBase(graph(1, O));
      check("recovery", !o.areNodesMapping(0, 0));
      o.setQuery(graph(1, O));
      check("directNode", o.getSimilarityNodes(0, 0) == 1);
      check("recovery", o.areNodesMapping(0, 0));
    }
  }

  private static void permutations() {
    var matcher = new DescriptorHandlerFlexophore().getNewCompleteGraphMatcher();
    var o = (ObjectiveBlurFlexophoreHardMatchUncovered) matcher.getObjectiveCompleteGraph();
    o.setSlidingWindowDistHistNull();
    // Every permutation of n equivalent points is a distinct optimal assignment.
    for (int n : new int[] {3, 1, 2, 4, 1}) {
      for (int bin : new int[] {10, 0}) {
        matcher.set(uniform(n, bin), uniform(n, bin));
        var score = matcher.calculateSimilarity();
        check(bin == 0 && n > 1 ? "rawMatch" : "matchScore", score == 1);
        var top = matcher.getSolutionsTop();
        var expected = IntStream.rangeClosed(1, n).reduce(1, (a, b) -> a * b);
        String path = n == 1 ? "singleton" : bin == 0 ? "rawTop" : "positiveTop";
        Set<List<Byte>> assignments = new HashSet<>();
        for (var s : top) {
          var mapping = new ArrayList<Byte>();
          for (byte i = 0; i < n; i++) mapping.add(s.getIndexCorrespondingBaseNode(i));
          check(
              "bijection",
              s.getSizeHeap() == n
                  && s.getNodesQuery() == n
                  && new HashSet<>(mapping).size() == n
                  && Collections.min(mapping) >= 0
                  && Collections.max(mapping) < n);
          assignments.add(mapping);
        }
        check(path, top.size() == expected && assignments.size() == expected);
        var best = matcher.getBestMatchingSolution();
        check(n == 1 ? "singletonBest" : "best", best.getSizeHeap() == n);
        int before = best.getSizeHeap();
        matcher.set(graph(bin, C), graph(bin, O));
        check(
            "empty",
            matcher.calculateSimilarity() == 0
                && matcher.getSolutionsTop().isEmpty()
                && matcher.getBestMatchingSolution().getSizeHeap() == 0);
        check("snapshot", best.getSizeHeap() == before);
      }
    }
  }

  private static void handler() {
    var h = new DescriptorHandlerFlexophore();
    var pair = graph(10, N, O).getMolDistHist();
    var triple = graph(10, C, N, O).getMolDistHist();
    pair.setNodeAtoms(new int[][] {{1}, {0}});
    triple.setNodeAtoms(new int[][] {{1}, {2}, {0}});
    var one = graph(10, O).getMolDistHist();
    one.setNodeAtoms(new int[][] {{0}});
    for (boolean mode : new boolean[] {false, true, false}) {
      h.setModeQuery(mode);
      check(
          "direction",
          h.getSimilarity(triple, pair)
              == (mode ? 0 : DescriptorHandlerFlexophore.normalizeValue(1f / 6)));
      check(
          "direction",
          h.getSimilarity(pair, triple)
              == (mode ? 1 : DescriptorHandlerFlexophore.normalizeValue(1f / 6)));
      var previous = h.getRecentSolution();
      check("singleScore", h.getSimilarity(one, one) == 1);
      var current = h.getRecentSolution();
      check(
          "singleMap", current.getSizeHeap() == 1 && current.getIndexCorrespondingBaseNode(0) == 0);
      check(
          "previous",
          previous.getSizeHeap() == 2
              && previous.getIndexCorrespondingBaseNode(0) == 1
              && previous.getIndexCorrespondingBaseNode(1) == 2);
      var single = h.getBestMatch(one, one);
      check(
          "singleMap",
          single != null && single.getSizeHeap() == 1 && single.getSimilarityNode(0) == 1);
    }
    var colors = new FlexophoreAtomContributionColors(pair, triple, 2, 3);
    check("excluded", colors.getRefARGB()[1] == 0 && colors.getRefRadius()[1] == 0);
    for (int i = 0; i < 2; i++) {
      int ref = 2 * i;
      check(
          "color",
          colors.getMolRadius()[i] == 1
              && colors.getRefRadius()[ref] == 1
              && colors.getMolARGB()[i] >>> 24 == 255
              && colors.getMolARGB()[i] == colors.getRefARGB()[ref]);
    }
    var singleColors = new FlexophoreAtomContributionColors(one, one, 1, 1);
    check("noEdge", singleColors.getMolRadius() == null && singleColors.getRefRadius() == null);
  }

  // A two-point query into three equivalent points has 3*2 valid ordered
  // injections. Holding the first assignment fixed leaves two distinct choices.
  private static void alternatives() {
    var matcher = new DescriptorHandlerFlexophore().getNewCompleteGraphMatcher();
    for (int n : new int[] {3, 4, 3}) {
      matcher.set(uniform(n, 10), uniform(2, 10));
      // The base spans n-1 edges, only one of which is covered.
      check(
          "coverage", Math.abs(matcher.calculateSimilarity() - 2.0 / n / (n - 1) / (n - 1)) < 1e-7);
      var top = matcher.getSolutionsTop();
      check("alternatives", top.size() == n * (n - 1));
      for (var x : top)
        for (var y : top) {
          boolean same =
              x.getIndexCorrespondingBaseNode(0) == y.getIndexCorrespondingBaseNode(0)
                  && x.getIndexCorrespondingBaseNode(1) == y.getIndexCorrespondingBaseNode(1);
          check("identity", x.equals(y) == same);
        }
    }
  }

  private static void thresholds() {
    var s = identity(2);
    for (double limit : new double[] {.15, .65}) {
      var o = new ObjectiveBlurFlexophoreHardMatchUncovered(-1, 1, .89, limit);
      o.setQuery(graph(10, N, O));
      for (int bin : new int[] {14, 16, 10, 14}) {
        o.setBase(graph(bin, N, O));
        o.setOptimisticHistogramSimilarity(true);
        check("optimistic", o.isValidSolution(s));
        o.setOptimisticHistogramSimilarity(false);
        // The two seven-bin windows overlap by (7 - |bin - 10|) bins.
        check("threshold", o.isValidSolution(s) == ((7 - Math.abs(bin - 10)) / 7.0 >= limit));
      }
    }
  }

  private static class Controlled extends DescriptorHandlerFlexophore {
    final Exception cause = new Exception("forced failure");
    boolean fail;

    Controlled() {
      creatorMolDistHistViz =
          new CreatorMolDistHistViz() {
            @Override
            public MolDistHistViz create(StereoMolecule m) throws Exception {
              if (fail) throw cause;
              return createFromGivenConformation(m);
            }
          };
    }
  }

  private static void fragments() throws Exception {
    var h = new Controlled();
    h.setIncludeNodeAtoms(true);
    for (String prefix : new String[] {"", "O.", "O.O."}) {
      for (boolean explicit : new boolean[] {true, false}) {
        int start = prefix.length() / 2;
        h.fail = true;
        var failed = h.createDescriptor(new SmilesParser().parseMolecule("Oc1ccccc1"));
        check("sentinel", failed == DescriptorHandlerFlexophore.FAILED_OBJECT);
        check("cause", h.getRecentException() == h.cause);
        h.fail = false;
        var m = new SmilesParser().parseMolecule(prefix + "Oc1ccccc1");
        if (explicit) m.addBond(start, m.addAtom(1), 1);
        m.ensureHelperArrays(Molecule.cHelperCIP);
        MolDistHist descriptor;
        try {
          descriptor = h.createDescriptor(m);
        } catch (ArrayIndexOutOfBoundsException e) {
          if (!explicit
              || start == 0
              || !e.getStackTrace()[0].getMethodName().equals("createDescriptor")) throw e;
          check("atomMap", false);
          continue;
        }
        var atoms = descriptor.getNodeAtoms();
        var ring = atoms[1].clone();
        Arrays.sort(ring);
        check(
            "atomMap",
            atoms.length == 2
                && Arrays.equals(atoms[0], new int[] {start})
                && Arrays.equals(ring, IntStream.range(start, start + 7).toArray()));
        check("cleared", h.getRecentException() == null);
      }
    }
  }

  public static void main(String[] args) throws Exception {
    if (args.length > 1 || (args.length == 1 && !args[0].equals("observe")))
      throw new IllegalArgumentException("[observe]");
    replacements();
    permutations();
    handler();
    alternatives();
    thresholds();
    fragments();
    checks.forEach(
        (path, total) ->
            System.out.printf("%s %d %d%n", path, total, failures.getOrDefault(path, 0)));
    if (args.length == 0 && !failures.isEmpty()) throw new AssertionError(failures);
  }
}
