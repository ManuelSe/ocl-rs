import com.actelion.research.chem.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.Random;

/**
 * Three internally disjoint paths from 0 to 1. Input is three edge counts, a tab and a color per
 * vertex (0 C, 1 N, 2 O, 3 carbon-13). Vertices 0 and 1 are C or N. Internal vertices start at 2 in
 * path order. Output appends tab-separated IDCode, implicit H counts, minimum atom ring sizes and
 * minimum bond ring sizes. Each measurement occupies one digit in input order.
 */
class BridgeCorpus {
  private static final int[] ELEMENT = {6, 7, 8, 6};
  private static final int MODE = Canonizer.NEGLECT_ANY_STEREO_INFORMATION;

  private record Measurements(String hydrogens, String atomRings, String bondRings) {}

  private final String line;
  private final int[] colors, from, to;

  private BridgeCorpus(String line) {
    this.line = line;
    if (line.length() < 8 || line.charAt(3) != '\t') throw new IllegalArgumentException(line);
    int n = line.length() - 4;
    colors = new int[n];
    for (int i = 0; i < n; i++) {
      colors[i] = line.charAt(4 + i) - '0';
      if (colors[i] < 0 || colors[i] > (i < 2 ? 1 : 3)) throw new IllegalArgumentException(line);
    }
    from = new int[n + 1];
    to = new int[n + 1];
    int atom = 2, bond = 0;
    boolean direct = false;
    for (int path = 0; path < 3; path++) {
      int length = line.charAt(path) - '0';
      if (length < 1 || length > 9 || bond + length > n + 1 || (direct && length == 1))
        throw new IllegalArgumentException(line);
      if (length == 1) direct = true;
      int previous = 0;
      for (int step = 1; step <= length; step++) {
        int next = step == length ? 1 : atom++;
        from[bond] = previous;
        to[bond++] = next;
        previous = next;
      }
    }
    if (atom != n || bond != n + 1) throw new IllegalArgumentException(line);
  }

  private enum Order {
    ORIGINAL,
    REVERSED,
    SHUFFLED
  }

  private static int[] positions(int n, Order order, Random rng) {
    int[] result = new int[n];
    for (int i = 0; i < n; i++) {
      if (order == Order.SHUFFLED) {
        int j = rng.nextInt(i + 1);
        result[i] = result[j];
        result[j] = i;
      } else {
        result[i] = order == Order.REVERSED ? n - 1 - i : i;
      }
    }
    return result;
  }

  private StereoMolecule build(Order order, int[] map) {
    int n = colors.length;
    var m = new StereoMolecule(n, n + 1);
    var rng = new Random(3890021L + line.hashCode());
    for (int source : positions(n, order, rng)) {
      int color = colors[source];
      map[source] = m.addAtom(ELEMENT[color]);
      if (color == 3) m.setAtomMass(map[source], 13);
    }
    for (int i : positions(n + 1, order, rng)) {
      boolean flip = order == Order.REVERSED || (order == Order.SHUFFLED && rng.nextBoolean());
      int a = flip ? to[i] : from[i];
      int b = flip ? from[i] : to[i];
      m.addBond(map[a], map[b], Molecule.cBondTypeSingle);
    }
    return m;
  }

  private char digit(int value) {
    if (value < 0 || value > 9)
      throw new AssertionError("not a single digit " + value + " in " + line);
    return (char) ('0' + value);
  }

  private Measurements measure(StereoMolecule m, int[] map) {
    int n = colors.length;
    if (m == null
        || m.isFragment()
        || m.getAllAtoms() != n
        || m.getAllBonds() != n + 1
        || map.length != n) throw new AssertionError("graph " + line);
    m.ensureHelperArrays(Molecule.cHelperRings);
    boolean[] seen = new boolean[n];
    var h = new StringBuilder(n);
    var atoms = new StringBuilder(n);
    var bonds = new StringBuilder(n + 1);
    for (int i = 0; i < n; i++) {
      int a = map[i];
      if (a < 0
          || a >= n
          || seen[a]
          || m.getAtomicNo(a) != ELEMENT[colors[i]]
          || m.getAtomMass(a) != (colors[i] == 3 ? 13 : 0)
          || m.getAtomCharge(a) != 0
          || m.isAromaticAtom(a)) throw new AssertionError("atom " + i + " in " + line);
      seen[a] = true;
      h.append(digit(m.getImplicitHydrogens(a)));
      atoms.append(digit(m.getAtomRingSize(a)));
    }
    for (int i = 0; i <= n; i++) {
      int b = m.getBond(map[from[i]], map[to[i]]);
      if (b < 0 || m.getBondOrder(b) != 1 || m.isAromaticBond(b))
        throw new AssertionError("edge " + i + " in " + line);
      bonds.append(digit(m.getBondRingSize(b)));
    }
    return new Measurements(h.toString(), atoms.toString(), bonds.toString());
  }

  private String observe(IDCodeParser decoder) {
    var map = new int[colors.length];
    var m = build(Order.ORIGINAL, map);
    var values = measure(m, map);
    var encoder = new Canonizer(m, MODE);
    String id = encoder.getIDCode();
    if (id == null || id.isEmpty()) throw new AssertionError("IDCode " + line);
    for (var order : new Order[] {Order.REVERSED, Order.SHUFFLED}) {
      var permuted = build(order, map);
      if (!values.equals(measure(permuted, map))
          || !id.equals(new Canonizer(permuted, MODE).getIDCode()))
        throw new AssertionError(order + " permutation " + line);
    }
    var decoded = decoder.getCompactMolecule(id);
    if (!values.equals(measure(decoded, encoder.getGraphIndexes()))
        || !id.equals(new Canonizer(decoded, MODE).getIDCode()))
      throw new AssertionError("round trip " + line);
    return line
        + '\t'
        + id
        + '\t'
        + values.hydrogens()
        + '\t'
        + values.atomRings()
        + '\t'
        + values.bondRings();
  }

  public static void main(String[] args) throws IOException {
    if (args.length != 1) throw new IllegalArgumentException("Expected one new output file");
    var decoder = new IDCodeParser(false);
    // Keep launcher diagnostics out of the TSV and propagate write and close failures.
    try (var in = new BufferedReader(new InputStreamReader(System.in, StandardCharsets.US_ASCII));
        var out =
            Files.newBufferedWriter(
                Path.of(args[0]), StandardCharsets.US_ASCII, StandardOpenOption.CREATE_NEW)) {
      for (String line; (line = in.readLine()) != null; ) {
        out.write(new BridgeCorpus(line).observe(decoder));
        out.write('\n');
      }
    }
  }
}
