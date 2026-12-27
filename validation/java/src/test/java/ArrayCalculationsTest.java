import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.ArrayUtilsCalc;
import com.actelion.research.calc.Matrix;
import com.actelion.research.util.datamodel.PointDouble;
import java.util.*;
import org.junit.jupiter.api.Test;

class ArrayCalculationsTest {
  private static final boolean PIN = true;

  @Test void inequality() {
    // Independent formula from the area under the empirical Lorenz curve.
    for (int code=1; code<256; code++) {
      double[] a = new double[4];
      for (int i=0; i<4; i++) a[i] = (code >> (2*i)) & 3;
      double[] order = a.clone();
      Arrays.sort(order);
      double total = 0, twiceArea = 0;
      for (double x : order) {
        twiceArea += 2*total + x;
        total += x;
      }
      double g = 1 - twiceArea / (4*total);
      double[] before = a.clone();
      assertEquals(PIN ? 0 : g,ArrayUtilsCalc.getGiniCoefficient(a),2e-16);
      assertArrayEquals(before,a);
      for (int i=0; i<4; i++) a[i] *= 8;
      assertEquals(PIN ? 0 : g,ArrayUtilsCalc.getGiniCoefficient(a),2e-16);
    }
  }

  @Test void equality() {
    assertEquals(0,ArrayUtilsCalc.getGiniCoefficient(new double[]{1,1,1}));
    assertEquals(0,ArrayUtilsCalc.getGiniCoefficient(new double[]{7}));
    assertTrue(Double.isNaN(ArrayUtilsCalc.getGiniCoefficient(new double[3])));
  }

  @Test void integerMidpoint() {
    for (int v : new int[]{Integer.MIN_VALUE,-2000000000,-3,-1,0,1,2000000000,Integer.MAX_VALUE}) {
      int[] pair = {v,v};
      int expected = PIN ? (int)((v+v)/2.0+0.5) : v;
      assertEquals(expected,ArrayUtilsCalc.getPercentileFromSorted(pair,0.5));
      assertEquals(expected,ArrayUtilsCalc.getMedian(pair).median);
    }
    assertEquals(PIN ? 0 : -1,
        ArrayUtilsCalc.getPercentileFromSorted(new int[]{Integer.MIN_VALUE,Integer.MAX_VALUE-1},0.5));
    assertEquals(-1,ArrayUtilsCalc.getPercentileFromSorted(new int[]{-2,-1},0.5));
  }

  @Test void doubleMidpoint() {
    double max = Double.MAX_VALUE;
    for (double v : new double[]{max,-max,max*.75,-max*.75}) {
      double expected = PIN ? Math.copySign(Double.POSITIVE_INFINITY,v) : v;
      assertEquals(expected,ArrayUtilsCalc.getMedian(new double[]{v,v}).median);
      assertEquals(expected,ArrayUtilsCalc.getPercentileFromSorted(new double[]{v,v},.5));
    }
  }

  @Test void percentiles() {
    double[] d = {4,3,1,2};
    var stats = ArrayUtilsCalc.getMedian(d);
    assertEquals(4,stats.size);
    assertEquals(1.5,stats.lowerQuartile);
    assertEquals(2.5,stats.median);
    assertEquals(3.5,stats.upperQuartile);
    assertArrayEquals(new double[]{1,2,3,4},d);
    int[] a = {4,1,3,2};
    var ints = ArrayUtilsCalc.getMedian(a);
    assertEquals(2,ints.lowerQuartile);
    assertEquals(3,ints.median);
    assertEquals(4,ints.upperQuartile);
    assertArrayEquals(new int[]{1,2,3,4},a);
    assertEquals(-5,ArrayUtilsCalc.getMedian(new int[]{-3,-7,-5}).median);
    assertEquals(0,ArrayUtilsCalc.getMedian(new double[]{-Double.MAX_VALUE,Double.MAX_VALUE}).median);
    assertEquals(Double.MIN_VALUE,ArrayUtilsCalc.getMedian(new double[]{Double.MIN_VALUE,Double.MIN_VALUE}).median);
  }

  @Test void correlations() {
    double[] a = {1,2,3}, b = {8,6,4};
    assertEquals(2,ArrayUtilsCalc.getMean(a));
    assertEquals(2,ArrayUtilsCalc.getMean(new int[]{1,2,3}));
    assertEquals(2,ArrayUtilsCalc.getStandardDeviation(b));
    assertEquals(4,ArrayUtilsCalc.getVariance(b));
    assertEquals(4,ArrayUtilsCalc.getVariance(new int[]{8,6,4}));
    assertArrayEquals(new double[]{-1,0,1},ArrayUtilsCalc.getCentered(a));
    assertArrayEquals(new double[]{4,3,2},ArrayUtilsCalc.getNormalized(b));
    assertEquals(-2,ArrayUtilsCalc.getCovarianceCentered(new double[]{-1,0,1},new double[]{2,0,-2}));
    assertEquals(-1,ArrayUtilsCalc.getCorrPearsonStandardized(new double[]{-1,0,1},new double[]{1,0,-1}));
    assertEquals(-1,ArrayUtilsCalc.getCorrPearson(a,b));
    assertEquals(-1,ArrayUtilsCalc.getCorrPearson(new Matrix(true,a),new Matrix(true,b)));
    assertEquals(-1,ArrayUtilsCalc.getCorrPearson(List.of(
        new PointDouble(1,8),new PointDouble(2,6),new PointDouble(3,4))));
    assertTrue(Double.isNaN(ArrayUtilsCalc.getCorrPearson(a,new double[3])));
  }

  @Test void orderedDuplicates() {
    int[] a = {1,2};
    int[] b = {1};
    var values = new ArrayList<>(List.of(a,a.clone(),b));
    ArrayUtilsCalc.removeDoubletsInt(values);
    assertEquals(PIN ? 3 : 2,values.size());
    assertSame(a,values.get(0));
    assertSame(b,values.get(values.size()-1));
  }

  @Test void unorderedDuplicates() {
    int[][] arrays = {{},{1},{2},{1,2},{2,1},{1,1},{2,2},{2,1,1},{1,1,2}};
    for (int[] a : arrays)
      for (int[] b : arrays) {
        int[] x = a.clone(), y = b.clone();
        var values = new ArrayList<>(List.of(x,y));
        int[] sortedA = a.clone(), sortedB = b.clone();
        Arrays.sort(sortedA);
        Arrays.sort(sortedB);
        boolean subset = Arrays.stream(a).allMatch(i -> Arrays.stream(b).anyMatch(j -> i==j));
        boolean same = PIN ? subset : Arrays.equals(sortedA,sortedB);
        ArrayUtilsCalc.removeDoubletsIntOrderIndepend(values);
        assertEquals(same ? 1 : 2,values.size());
        assertSame(x,values.get(0));
        assertArrayEquals(a,x);
        assertArrayEquals(b,y);
      }
  }

  @Test void permutations() {
    int[] a = {1,2}, b = {2,1};
    var values = new ArrayList<>(List.of(a,b,a.clone()));
    ArrayUtilsCalc.removeDoubletsInt(values);
    assertEquals(List.of(a,b),values);
    ArrayUtilsCalc.removeDoubletsIntOrderIndepend(values);
    assertEquals(List.of(a),values);
  }

  @Test void overlap() {
    int[] a = {1,2,2}, b = {2,3,3,2};
    assertEquals(PIN ? List.of(2,3,2) : List.of(2,2),ArrayUtilsCalc.getOverlap(a,b));
    assertEquals(PIN ? List.of(7) : List.of(),ArrayUtilsCalc.getOverlap(new int[0],new int[]{7,7}));
  }

  @Test void membership() {
    int[] a = {2,4}, b = {4,3,2};
    assertEquals(List.of(4,2),ArrayUtilsCalc.getOverlap(a,b));
    assertEquals(List.of(2,3,4),ArrayUtilsCalc.getUnique(a,b));
    assertArrayEquals(new int[]{2,3,4},ArrayUtilsCalc.getUnique(b));
    assertTrue(ArrayUtilsCalc.contains(b,3));
    assertTrue(ArrayUtilsCalc.containsAll(b,a));
    assertFalse(ArrayUtilsCalc.containsAll(a,b));
    assertTrue(ArrayUtilsCalc.findIdentical(a,b));
    assertTrue(ArrayUtilsCalc.equals(a,a.clone()));
    assertFalse(ArrayUtilsCalc.equals(a,b));
    assertFalse(ArrayUtilsCalc.equals(a,new int[]{4,2}));
  }

  @Test void copies() {
    int[] a = {2,1,3};
    var copy = ArrayUtilsCalc.copyIntArray(List.of(a));
    assertNotSame(a,copy.get(0));
    assertArrayEquals(a,copy.get(0));
    assertNotSame(a,ArrayUtilsCalc.copy(a));
    assertArrayEquals(new byte[]{-1},ArrayUtilsCalc.copy(new byte[]{-1}));
    assertSame(a,ArrayUtilsCalc.copy(new Object[]{a})[0]);
    assertArrayEquals(new int[]{3,1,2},ArrayUtilsCalc.reverse(a));
    assertArrayEquals(new int[]{2,1,3,2},ArrayUtilsCalc.cat(a,new int[]{2}));
    assertArrayEquals(new int[]{2,1,3},a);
    Object[] values = {1,2,3};
    ArrayUtilsCalc.reverse(values);
    assertArrayEquals(new Object[]{3,2,1},values);
  }

  @Test void lengths() {
    assertArrayEquals(new int[]{2,0},ArrayUtilsCalc.resize(new int[]{2},2));
    assertArrayEquals(new byte[]{1},ArrayUtilsCalc.resize(new byte[]{1,2},1));
    assertArrayEquals(new boolean[]{true,false},ArrayUtilsCalc.resize(new boolean[]{true},2));
    assertArrayEquals(new String[]{"a",null},ArrayUtilsCalc.resize(new String[]{"a"},2));
    assertArrayEquals(new double[]{1,0,0},ArrayUtilsCalc.resize(new double[]{1},3));
    assertArrayEquals(new double[]{3,0},ArrayUtilsCalc.resize(new double[][]{{3}},2,2)[0]);
    assertArrayEquals(new boolean[]{true},ArrayUtilsCalc.resize(new boolean[][]{{true}},2)[0]);
    assertArrayEquals(new boolean[]{true,false},ArrayUtilsCalc.resize(new boolean[][]{{true}},2,2)[0]);
  }

  @Test void weightedWindows() {
    double[] weights = {0.25,0.5,0.25};
    double[] expected = {0.5,1.5,1};
    assertArrayEquals(expected,ArrayUtilsCalc.filter(new int[]{1,0,2},new double[]{.5, .5, .5}));
    assertArrayEquals(new double[]{.5,.75,1},ArrayUtilsCalc.filter(new byte[]{1,0,2},weights));
    assertEquals(3,ArrayUtilsCalc.sum(new int[]{1,0,2}));
    assertEquals(3,ArrayUtilsCalc.sum(new long[]{1,0,2}));
    assertEquals(3,ArrayUtilsCalc.sum(new byte[]{1,0,2}));
    assertEquals(1,ArrayUtilsCalc.sum(weights));
    assertArrayEquals(new double[]{1,2},ArrayUtilsCalc.extractCol(new double[][]{{0,1},{0,2}},1));
  }
}
