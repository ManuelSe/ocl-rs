import static com.actelion.research.util.DoubleVec.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.DoubleVec;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.text.DecimalFormatSymbols;
import java.util.*;
import java.util.function.Consumer;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.Isolated;

@Isolated // One test temporarily redirects stderr to check an upstream diagnostic.
class DoubleVecTest {
  private static final boolean PIN = true;

  private static DoubleVec v(double... data) {
    return new DoubleVec(data, true);
  }

  private static Vector<Double> pair() {
    return new Vector<>(List.of(3., 4.));
  }

  @Test
  void storage() {
    double[] a = {3, 4};
    int[] b = {3, 4};
    var c = pair();
    var d = v(3, 4);
    var copies =
        List.of(
            new DoubleVec(a),
            new DoubleVec(a, false),
            new DoubleVec(a, true),
            new DoubleVec(b),
            new DoubleVec(c),
            new DoubleVec(c, false),
            new DoubleVec(c, true),
            new DoubleVec(d),
            new DoubleVec(d, true),
            new DoubleVec(d, false),
            (DoubleVec) d.clone());
    a[0] = b[0] = 0;
    c.clear();
    d.set(0.);
    for (var x : copies) {
      assertEquals(2, x.size());
      assertArrayEquals(new double[] {3, 4}, x.get());
      assertSame(x.get(), x.toArray());
      x.toArray()[0] = 1;
      assertEquals(1, x.get(0));
      assertEquals(4, x.get(1));
    }
    d.set(new double[] {0, 1, 2, 3});
    d.set(1, 3, -2);
    assertArrayEquals(new double[] {0, -2, -2, 3}, d.get());
    d.set(1, 8);
    double[] before = d.get();
    d.reduce(new Vector<>(List.of(3, 1, 1, 2)));
    assertArrayEquals(new double[] {3, 8, 8, -2}, d.get());
    assertArrayEquals(new double[] {0, 8, -2, 3}, before);
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> d.reduce(new Vector<>(List.of(0, 4))));
    assertArrayEquals(new double[] {3, 8, 8, -2}, d.get());
    d.reduce(new Vector<>());
    assertEquals(0, d.size());
    d.set(b);
    b[0] = 5;
    assertArrayEquals(new double[] {0, 4}, d.get());
    d.set(a);
    a[0] = 5;
    assertArrayEquals(new double[] {0, 4}, d.get());
    assertThrows(NegativeArraySizeException.class, () -> new DoubleVec(-1));
    assertThrows(NullPointerException.class, () -> new DoubleVec((double[]) null));
  }

  @Test
  void arithmetic() throws Exception {
    var a = v(3, 4);
    var b = v(-1, 2);
    assertArrayEquals(new double[] {2, 6}, a.add(b).get());
    assertArrayEquals(new double[] {2, 6}, plus(b, a).get());
    assertArrayEquals(new double[] {4, 2}, a.sub(b).get());
    assertArrayEquals(new double[] {-4, -2}, minus(b, a).get());
    assertArrayEquals(new double[] {-3, 8}, multEl(a, b).get());
    assertArrayEquals(new double[] {-3, 2}, devide(a, b).get());
    assertArrayEquals(new double[] {6, 8}, a.mult(2).get());
    assertArrayEquals(new double[] {3, 4}, a.get());
    assertArrayEquals(new double[] {-1, 2}, b.get());
    assertEquals(5, mult(a, b));
    assertEquals(5, a.getNorm());
    assertEquals(72, cubicDistance(a, b));
    assertEquals(Math.sqrt(6), getManhattanBlockDistance(a, b)); // pin convention
    assertEquals(Math.sqrt(20), euclideanDistance(a, b));
    assertEquals(Math.sqrt(20), euclideanDistance(b.get(), a.get()));
    assertEquals(Math.sqrt(20), distance(a, b, EUCLIDEAN));
    assertEquals(0.2, getTanimotoSimilarity(a, b));
    assertEquals(0.2, getTanimotoSimilarity(a.mult(2), b.mult(2)));
    a.norm2One();
    assertArrayEquals(new double[] {0.6, 0.8}, a.get());
    assertEquals(0.6, getCosine(a, v(1, 0)));
    assertEquals(0.8, distance(v(0, 1), a, COSINE));
    assertEquals(-1, getCosine(a, a.mult(-1)));
    assertThrows(RuntimeException.class, () -> a.add(v(0)));
    assertEquals(
        "Unknown distance metric.",
        assertThrows(Exception.class, () -> distance(a, b, 0)).getMessage());
    assertEquals(0, mult(v(1e16, 1, -1e16), v(1, 1, 1)));
    assertEquals(1, mult(v(1e16, -1e16, 1), v(1, 1, 1)));
  }

  @Test
  void exceptionalDoubles() {
    var zero = new DoubleVec(2);
    assertTrue(Double.isNaN(getTanimotoDistance(zero, zero)));
    assertTrue(Double.isNaN(overlapDistance(zero, v(1, 2))));
    assertArrayEquals(
        new double[] {Double.NEGATIVE_INFINITY, Double.NaN}, devide(v(-1, 0), zero).get());
    zero.norm2One();
    assertArrayEquals(new double[] {Double.NaN, Double.NaN}, zero.get());
    assertFalse(zero.equals(zero));
    assertFalse(zero.equal(zero));
    assertTrue(v(-0.).equal(v(0.)));
    assertTrue(v(-0.).equals(v(0.)));
    assertEquals(0, v(-0.).compareTo(v(0.)));
    assertFalse(v(1).equals((Object) v(1)));
    assertEquals(Double.POSITIVE_INFINITY, v(Double.MAX_VALUE).getNorm());
    assertEquals(0, v(Double.MIN_VALUE).getNorm());
  }

  private static DoubleVec mask(int n) {
    return v(n & 1, (n >> 1) & 1, (n >> 2) & 1, (n >> 3) & 1);
  }

  @Test
  void subsets() throws Exception {
    // Independent oracle from sets. Test ordered pairs, including the empty set.
    for (int i = 0; i < 16; i++)
      for (int j = 0; j < 16; j++) {
        var a = mask(i);
        var b = mask(j);
        int both = Integer.bitCount(i & j);
        int either = Integer.bitCount(i | j);
        int changed = Integer.bitCount(i ^ j);
        int smaller = Math.min(Integer.bitCount(i), Integer.bitCount(j));
        double similarity = (double) both / either;
        assertEquals(both, mult(a, b));
        assertEquals(changed, getEuclideanDistanceFast(a, b));
        assertEquals(changed, distance(a, b, EUCLIDEAN_FAST));
        assertEquals(Math.sqrt(changed), euclideanDistance(a, b));
        assertEquals(1. - (double) both / smaller, overlapDistance(a, b));
        assertEquals(similarity, distance(a, b, TANIMOTO));
        assertEquals(1. - similarity, distance(a, b, TANIMOTO_INV));
        assertEquals(1. - similarity, getTanimotoDistanceDotProd(a, b));
        assertEquals(1. - similarity, getTanimotoDistance(a, b));
        assertEquals(similarity, getTanimotoSimilarity(a.get(), b.get()));
        assertEquals(1. - similarity, getTanimotoDistance(a.get(), b.get()));
        assertEquals(i == j, a.equal(b));
        assertEquals(i == j, a.equals(b));
        assertEquals(
            Integer.compare(Integer.reverse(i) >>> 28, Integer.reverse(j) >>> 28), a.compareTo(b));
      }
  }

  @Test
  void fastTail() throws Exception {
    PrintStream original = System.err;
    var bytes = new ByteArrayOutputStream();
    try (var capture = new PrintStream(bytes)) {
      System.setErr(capture);
      for (int n = 0; n <= 33; n++) {
        var x = new DoubleVec(n);
        var y = new DoubleVec(n);
        for (int k = 1; k <= n; k++) x.set(k - 1, k);
        int squares = n * (n + 1) * (2 * n + 1) / 6;
        bytes.reset();
        assertEquals(squares, getEuclideanDistanceFast(x, y));
        assertEquals(squares, distance(y, x, EUCLIDEAN_FAST));
        if (PIN && n % 4 != 0)
          assertTrue(bytes.toString().contains("ArrayIndexOutOfBoundsException"));
        else assertEquals(0, bytes.size());
      }
      if (PIN) assertEquals(9, getEuclideanDistanceFast(v(3, 4), v(0)));
      else
        assertThrows(
            ArrayIndexOutOfBoundsException.class, () -> getEuclideanDistanceFast(v(3, 4), v(0)));
    } finally {
      System.setErr(original);
    }
  }

  @Test
  void cachedMutation() throws Exception {
    var b = v(1);
    for (var a :
        List.of(
            new DoubleVec(new int[] {1}),
            new DoubleVec(b, false),
            new DoubleVec(new double[] {1}),
            (DoubleVec) b.clone())) {
      assertEquals(PIN ? Double.NaN : 0, distance(a, b, TANIMOTO_INV));
    }
    List<Consumer<DoubleVec>> changes =
        List.of(
            x -> x.set(1.),
            x -> x.set(0, 1.),
            x -> x.set(0, 1, 1.),
            x -> x.set(new int[] {1}),
            x -> x.set(new double[] {1}),
            x -> x.initRND(1, 1),
            x -> x.initRND(new double[][] {{1}, {1}}),
            x -> x.addNoise(1, 1, 1),
            x -> x.setRNDvalue(1, 0),
            DoubleVec::norm2One);
    for (var change : changes) {
      var a = v(2);
      assertEquals(1. - 2. / 3., getTanimotoDistanceDotProd(a, b));
      change.accept(a);
      assertEquals(1, a.get(0));
      assertEquals(0, getTanimotoDistance(a, b));
      assertEquals(PIN ? 0.75 : 0, getTanimotoDistanceDotProd(a, b));
      assertEquals(PIN ? 0.75 : 0, distance(b, a, TANIMOTO_INV));
    }
    for (Consumer<DoubleVec> randomize :
        List.<Consumer<DoubleVec>>of(x -> x.addRNDvalue(50), x -> x.setRNDvalue(2))) {
      var a = v(2);
      randomize.accept(a);
      double x = a.get(0);
      assertTrue(x >= 1 && x <= 3);
      assertEquals(1 - x / ((PIN ? 4 : x * x) + 1 - x), getTanimotoDistanceDotProd(a, b));
    }
    var reduced = v(2, 1);
    reduced.reduce(new Vector<>(List.of(1)));
    assertEquals(PIN ? 0.8 : 0, getTanimotoDistanceDotProd(reduced, b));
    for (boolean get : new boolean[] {true, false}) {
      var a = v(2);
      var alias = get ? a.get() : a.toArray();
      alias[0] = 1;
      assertEquals(PIN ? 0.75 : 0, getTanimotoDistanceDotProd(a, b));
      alias[0] = 3;
      assertEquals(PIN ? -0.5 : 1. - 3. / 7., getTanimotoDistanceDotProd(a, b));
    }
  }

  @Test
  void ordering() {
    var a = v(2);
    var b = v(2, 0);
    if (PIN) {
      assertEquals(0, a.compareTo(b));
      assertTrue(a.equal(b));
      assertTrue(a.equals(b));
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> b.compareTo(a));
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> b.equal(a));
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> b.equals(a));
      assertEquals(0, v(1).compareTo(v(Double.NaN)));
      assertEquals(0, v(Double.NaN).compareTo(v(2)));
      assertTrue(v(1).compareTo(v(2)) < 0);
    } else {
      var ordered =
          List.of(
              v(),
              v(Double.NEGATIVE_INFINITY),
              v(-1, 1),
              v(0),
              a,
              b,
              v(2, 0, 0),
              v(Double.POSITIVE_INFINITY),
              v(Double.NaN),
              v(Double.NaN, 0),
              v(Double.NaN, 1));
      for (int i = 0; i < ordered.size(); i++)
        for (int j = 0; j < ordered.size(); j++) {
          var x = ordered.get(i);
          var y = ordered.get(j);
          assertEquals(Integer.compare(i, j), x.compareTo(y));
          assertEquals(i == j && i < 8, x.equal(y));
          assertEquals(i == j && i < 8, x.equals(y));
        }
    }
  }

  @Test
  void boundsAndFormatting() {
    var x = v(8, -4, 0);
    x.addNoise(0, 3, 3);
    x.setRNDvalue(0);
    assertArrayEquals(new double[] {8, -4, 0}, x.get());
    for (int i = 0; i < 64; i++) {
      x.set(new int[] {8, -4, 0});
      x.addRNDvalue(25);
      assertTrue(x.get(0) >= 6 && x.get(0) <= 10);
      assertTrue(x.get(1) >= -5 && x.get(1) <= -3);
      assertEquals(0, x.get(2));
    }
    x.initRND(new double[][] {{1, 2, 3}, {1, 2, 3}});
    assertArrayEquals(new double[] {1, 2, 3}, x.get());
    x.setRNDvalue(2);
    for (int k = 0; k < 3; k++) assertTrue(x.get(k) >= k && x.get(k) <= k + 2);
    var y = v(1.25, 2);
    var symbols = DecimalFormatSymbols.getInstance();
    String pattern = "1.250 2.000 ";
    assertEquals(localize(pattern, symbols), y.toString());
    assertEquals(localize("1.25 2.00 ", symbols), y.toString(2));
    assertEquals(localize("1 2 ", symbols), y.toString(0));
    assertEquals("", v().toString());
  }

  private static String localize(String digits, DecimalFormatSymbols symbols) {
    var text = new StringBuilder();
    for (char c : digits.toCharArray())
      text.append(
          c == '.'
              ? symbols.getDecimalSeparator()
              : c == ' ' ? c : (char) (symbols.getZeroDigit() + c - '0'));
    return text.toString();
  }
}
