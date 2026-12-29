import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StructureSearchDataSource;
import com.actelion.research.chem.descriptor.DescriptorHandlerLongFFP512;
import com.actelion.research.chem.hyperspace.BitSetTree;
import com.actelion.research.chem.hyperspace.BitSetTree.BitSetWithRow;
import com.actelion.research.chem.hyperspace.BitSetTree.Node;
import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.io.ObjectInputStream;
import java.io.ObjectOutputStream;
import java.lang.reflect.Proxy;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.List;

/** Diagnostic for the interaction between multiple descriptors per row and a result limit. */
public class ReviewCandidateRows {
  private static int cases, candidateErrors, entryErrors;

  private static BitSet bits(int mask) {
    return BitSet.valueOf(new long[] {mask});
  }

  private static Node leaf(List<BitSetWithRow> rows, int zero, int one) {
    return new Node(-1, bits(zero), bits(one), null, null, rows);
  }

  private static void check(Node root, List<BitSetWithRow> order, int query, int limit) {
    // Each mask has four bits. Scan in explicit left-then-right order.
    List<BitSetWithRow> entries = new ArrayList<>();
    List<Integer> rows = new ArrayList<>();
    for (var hit : order) {
      long mask = hit.bitset.isEmpty() ? 0 : hit.bitset.toLongArray()[0];
      if ((mask & query) != query) continue;
      if (entries.size() < limit) entries.add(hit);
      if (rows.size() < limit && !rows.contains(hit.row)) rows.add(hit.row);
    }
    var observed = new ArrayList<BitSetWithRow>();
    root.collectSuperSetsWithRows(bits(query), observed, limit);
    if (!entries.equals(observed)) entryErrors++;
    if (!Arrays.equals(
        root.filterRows(new long[] {query}, limit),
        rows.stream().mapToInt(Integer::intValue).toArray())) candidateErrors++;
    cases++;
  }

  private static void sweep() {
    int[] ids = {17, 4, 17, 8, 4, 91, 17};
    for (int a = 0; a < 16; a++)
      for (int b = 0; b < 16; b++) {
        int[] masks = {a, 15, b, 10, 12, 7, 15};
        var rows = new ArrayList<BitSetWithRow>();
        var left = new ArrayList<BitSetWithRow>();
        var right = new ArrayList<BitSetWithRow>();
        for (int i = 0; i < ids.length; i++) {
          var entry = new BitSetWithRow(bits(masks[i]), ids[i]);
          rows.add(entry);
          ((masks[i] & 1) == 0 ? left : right).add(entry);
        }
        var split = new Node(0, bits(0), bits(0), leaf(left, 1, 0), leaf(right, 0, 1), null);
        var both = new ArrayList<>(left);
        both.addAll(right);
        var single = leaf(rows, 0, 0);
        for (int q = 0; q < 16; q++)
          for (int cap = 0; cap <= 8; cap++) {
            check(single, rows, q, cap);
            check(split, both, q, cap);
          }
      }
  }

  private static long[] fingerprint(String s, boolean fragment) {
    var m = new SmilesParser().parseMolecule(s);
    m.setFragment(fragment);
    return DescriptorHandlerLongFFP512.getDefaultInstance().createDescriptor(m);
  }

  private static StructureSearchDataSource source(long[][][] data) {
    return (StructureSearchDataSource)
        Proxy.newProxyInstance(
            StructureSearchDataSource.class.getClassLoader(),
            new Class<?>[] {StructureSearchDataSource.class},
            (proxy, method, args) ->
                switch (method.getName()) {
                  case "getDescriptorColumn" -> "FragFp".equals(args[0]) ? 3 : -1;
                  case "getRowCount" -> data.length;
                  case "getStructureCount" -> data[(int) args[0]].length;
                  case "getDescriptor" -> {
                    if ((int) args[0] != 3 || (boolean) args[3]) throw new AssertionError();
                    yield data[(int) args[1]][(int) args[2]];
                  }
                  default -> throw new AssertionError(method.getName());
                });
  }

  private static BitSetTree roundTrip(BitSetTree tree) throws Exception {
    var out = new ByteArrayOutputStream();
    try (var writer = new ObjectOutputStream(out)) {
      writer.writeObject(tree);
    }
    try (var reader = new ObjectInputStream(new ByteArrayInputStream(out.toByteArray()))) {
      return (BitSetTree) reader.readObject();
    }
  }

  private static int sourceChecks(boolean serialize) throws Exception {
    String[][] input = {{"CCO", "OCC"}, {"CCCO"}, {"CCC", "CO"}, {"C=O"}, {"CCN"}, {"CC(=O)C"}};
    var data = new long[input.length][][];
    for (int i = 0; i < input.length; i++) {
      data[i] = new long[input[i].length][];
      for (int j = 0; j < input[i].length; j++) data[i][j] = fingerprint(input[i][j], false);
    }
    var tree = BitSetTree.createFromStructureSearchDataSource(source(data), "FragFp", 512);
    if (serialize) tree = roundTrip(tree);
    var n = new Node[1];
    if (!tree.testSubset(new BitSet(), n)) throw new AssertionError();
    int failures = 0;
    for (String text : new String[] {"CO", "CCO", "C=O", "CN"}) {
      long[] query = fingerprint(text, true);
      var matching = new ArrayList<Integer>();
      for (int row = 0; row < data.length; row++) {
        for (var fp : data[row]) {
          boolean pass = true;
          for (int k = 0; k < query.length; k++) if ((fp[k] & query[k]) != query[k]) pass = false;
          if (pass) {
            matching.add(row);
            break;
          }
        }
      }
      if (text.equals("CO") && !matching.equals(List.of(0, 1, 2)))
        throw new AssertionError(matching);
      System.out.println(
          text
              + " "
              + Arrays.toString(n[0].filterRows(query, 100))
              + " / "
              + Arrays.toString(n[0].filterRows(query, 2)));
      for (int cap = 0; cap <= 8; cap++)
        if (!Arrays.equals(
            n[0].filterRows(query, cap),
            matching.stream().limit(cap).mapToInt(Integer::intValue).toArray())) failures++;
    }
    return failures;
  }

  private static void stress() {
    List<BitSetWithRow> rows = new ArrayList<>();
    for (int i = 0; i < 100000; i++)
      for (int j = 0; j < 2; j++) rows.add(new BitSetWithRow(bits(3), i));
    var n = leaf(rows, 0, 0);
    int[] out = n.filterRows(new long[] {1}, 100000);
    if (out.length != 100000) throw new AssertionError(out.length);
    for (int i = 0; i < out.length; i++) if (out[i] != i) throw new AssertionError(i);
  }

  public static void main(String[] args) throws Exception {
    sweep();
    boolean serialize = Arrays.equals(args, new String[] {"require-serialized"});
    int sourceErrors = sourceChecks(serialize);
    System.out.printf(
        "cases=%d rowErrors=%d entryErrors=%d sourceErrors=%d%n",
        cases, candidateErrors, entryErrors, sourceErrors);
    if (serialize || Arrays.equals(args, new String[] {"require"})) {
      if (candidateErrors + entryErrors + sourceErrors != 0) throw new AssertionError();
      stress();
    } else if (args.length != 0) throw new IllegalArgumentException();
  }
}
