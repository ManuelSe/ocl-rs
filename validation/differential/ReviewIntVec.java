import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.descriptor.DescriptorHandlerFFP512;
import com.actelion.research.util.datamodel.IntVec;
import java.nio.ByteBuffer;
import java.util.*;

/** Standalone public API interaction checks. Pass "observe" for historical comparison. */
public class ReviewIntVec {
  private static final Map<String, int[]> counts = new TreeMap<>();

  private static void test(String key, boolean ok) {
    int[] c = counts.computeIfAbsent(key, k -> new int[2]);
    c[1]++;
    if (!ok) c[0]++;
  }

  private static boolean same(double a, double b) {
    return Double.compare(a, b) == 0;
  }

  private static boolean validKey(IntVec actual, int[] expected) {
    IntVec key = new IntVec(expected);
    return Arrays.equals(expected, actual.get())
        && new HashSet<>(Set.of(key)).contains(actual)
        && actual.hashCode() == key.hashCode()
        && actual.compareTo(key) == 0;
  }

  private static IntVec unpack(int[] raw) {
    try {
      return new IntVec(raw.clone(), false);
    } catch (RuntimeException bad) {
      return null;
    }
  }

  private static void descriptors() throws Exception {
    String[] molecules = {
      "CCO",
      "CCN",
      "CCCO",
      "CC(=O)O",
      "CC(=O)N",
      "CCCl",
      "CCBr",
      "C1CCCCC1",
      "c1ccccc1",
      "c1ccncc1",
      "Oc1ccccc1",
      "Nc1ccccc1",
      "CC#N",
      "CCOC",
      "CC(C)C",
      "NCCO"
    };
    var handler = new DescriptorHandlerFFP512();
    var words = new ArrayList<int[]>();
    for (String s : molecules) {
      int[] raw = handler.createDescriptor(new SmilesParser().parseMolecule(s));
      if (raw.length != 16) throw new AssertionError(s);
      words.add(raw);
      int[] binary = new int[512];
      for (int i = 0; i < 512; i++) binary[i] = raw[15 - i / 32] >>> (i % 32) & 1;
      test("packedBinary", validKey(new IntVec(binary, true), raw));
      var v = unpack(raw);
      test("wordInput", v != null && validKey(v, raw));
    }
    for (int[] q : words)
      for (int[] b : words) {
        int missing = 0, total = 0, common = 0, either = 0;
        for (int i = 0; i < 16; i++)
          for (int mask = 1; mask != 0; mask <<= 1) {
            boolean l = (q[i] & mask) != 0, r = (b[i] & mask) != 0;
            if (l) total++;
            if (l && !r) missing++;
            if (l && r) common++;
            if (l || r) either++;
          }
        double deficit = (double) missing / total;
        test("binaryScore", same(IntVec.getScoreQueryInBaseBitWise(q, b), deficit));
        test("handlerControl", same(handler.getSimilarity(q, b), (float) common / either));
        test(
            "bitOverlap",
            same(IntVec.getTanimotoDistBitWise(q, b), common == 0 ? 0 : (double) common / either));
        var target = new IntVec(new int[16]);
        target.copy(new IntVec(q));
        test("copiedKey", validKey(target, q));
        var source = unpack(q);
        boolean ok = false;
        if (source != null && source.size() == 16) {
          target = new IntVec(new int[16]);
          target.copy(source);
          ok = validKey(target, q);
          target.resize(17);
          ok &= validKey(target, Arrays.copyOf(q, 17));
          target.reduce(List.of(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15));
          ok &= validKey(target, q);
          ok &= same(IntVec.getScoreQueryInBaseBitWise(target, new IntVec(b)), deficit);
        }
        test("descriptorPipeline", ok);
      }
  }

  private static int[] packed(int[] data) {
    var buf = ByteBuffer.allocate(8);
    for (int x : data) buf.put((byte) x);
    return new int[] {buf.getInt(0), buf.getInt(4)};
  }

  private static boolean packedScore(IntVec a, IntVec b, int x, int y) {
    long dot = 3L * 5 + (long) x * y, total = 9 + 25 + (long) x * x + (long) y * y - dot;
    return IntVec.multByteWise(a, b) == dot
        && same(IntVec.getTanimotoDistInvByteWise(a, b), 1 - (double) dot / total)
        && same(IntVec.getScoreQueryInBaseByteWise(a, b), Math.max(0, x - y) / (3d + x));
  }

  private static void bytes() {
    for (int i = 0; i < 8; i++)
      for (int x = 0; x < 256; x++)
        for (int y : new int[] {0, 1, 127, 128, 255}) {
          int[] a = new int[8], b = new int[8];
          a[(i + 4) % 8] = 3;
          b[(i + 4) % 8] = 5;
          a[i] = x;
          b[i] = y;
          int[] expected = packed(a);
          var base = new IntVec(packed(b));
          test("unsignedScore", packedScore(new IntVec(expected), base, x, y));
          a[i] = 0;
          var edited = new IntVec(packed(a));
          edited.setByte(i, (byte) x);
          test("signedWrite", validKey(edited, expected));
          test("writeAndScore", validKey(edited, expected) && packedScore(edited, base, x, y));
          IntVec.incrementByte(edited.get(), i);
          edited.calculateHashCode();
          a[i] = (x + 1) % 256;
          test(
              "incrementAndScore",
              validKey(edited, packed(a)) && packedScore(edited, base, a[i], y));
        }
  }

  private static boolean scores(IntVec a, IntVec b, int x, int y) {
    double dot = 15L + (long) x * y, na = 9L + (long) x * x, nb = 25L + (long) y * y;
    return same(IntVec.getTanimotoDist(a, b), dot / (na + nb - dot))
        && same(IntVec.getCosine(a, b), dot / (Math.sqrt(na) * Math.sqrt(nb)))
        && same(a.getNorm(), Math.sqrt(na));
  }

  private static void words() {
    int[] magnitudes = {0, 1, 2, 255, 46340, 46341, 65536, 131072};
    for (int x : magnitudes)
      for (int y : magnitudes) {
        int[] q = {x, 3}, b = {y, 5};
        test("countScore", scores(new IntVec(q), new IntVec(b), x, y));
        var source = unpack(q);
        var target = new IntVec(new int[] {-3, -4});
        boolean ok = false;
        if (source != null && source.size() == 2) {
          target.copy(source);
          ok = validKey(target, q) && scores(target, new IntVec(b), x, y);
        }
        test("countPipeline", ok);
      }
  }

  public static void main(String[] args) throws Exception {
    descriptors();
    bytes();
    words();
    counts.forEach((key, n) -> System.out.println(key + " " + n[0] + "/" + n[1]));
    if (!Arrays.equals(args, new String[] {"observe"})
        && counts.values().stream().anyMatch(n -> n[0] != 0))
      throw new AssertionError("failed comparisons");
  }
}
