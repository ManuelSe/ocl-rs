import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.util.datamodel.IntVec;
import java.util.*;
import org.junit.jupiter.api.Test;

class IntScoresTest {
  private static final boolean PIN = true;

  private static IntVec v(int... data) {
    return new IntVec(data);
  }

  @Test
  void euclideanControl() {
    IntVec a = v(3, 4), b = v(0, 0);
    assertEquals(5, a.getNorm());
    assertEquals(5, IntVec.getEuclidDist(a, b));
    assertEquals(25, IntVec.getEuclidDistFast(b, a));
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> IntVec.getEuclidDistFast(a, v(1)));
  }

  @Test
  void wideSquares() {
    for (int n : new int[] {46341, 65536, Integer.MAX_VALUE}) {
      var a = v(n);
      var zero = v(0);
      double square = PIN ? n * n : (double) n * n;
      assertEquals(Math.sqrt(square), a.getNorm());
      assertEquals(Math.sqrt(square), IntVec.getEuclidDist(a, zero));
      assertEquals(square, IntVec.getEuclidDistFast(a, zero));
    }
    double span = PIN ? 1d : 4294967295d;
    var a = v(Integer.MIN_VALUE);
    var b = v(Integer.MAX_VALUE);
    assertEquals(span, IntVec.getEuclidDist(a, b));
    assertEquals(span * span, IntVec.getEuclidDistFast(a, b));
  }

  @Test
  void countControl() {
    IntVec a = v(3, 4, 0), b = v(1, 2, 2);
    assertEquals(11, IntVec.mult(a, b));
    assertEquals(11, IntVec.mult(b.get(), a.get()));
    assertEquals(11d / 23, IntVec.getTanimotoDist(a, b));
    assertEquals(11d / 23, IntVec.getTanimotoDist(b.get(), a.get()));
    assertEquals(1 - 11d / 23, IntVec.getTanimotoDistInv(a, b));
    assertEquals(4d / 7, IntVec.getScoreQueryInBase(a, b));
    assertEquals(2d / 5, IntVec.getScoreQueryInBase(b, a));
    assertEquals(0, IntVec.getScoreQueryInBase(v(0), v(0)));
    assertTrue(Double.isNaN(IntVec.getTanimotoDist(v(0), v(0))));
  }

  @Test
  void wideProducts() {
    IntVec a = v(65536), b = v(32768);
    double product = PIN ? -2147483648d : 2147483648d;
    assertEquals(product, IntVec.mult(a, b));
    assertEquals(product, IntVec.mult(a.get(), b.get()));
    double similarity = PIN ? -2d / 3 : 2d / 3;
    assertEquals(similarity, IntVec.getTanimotoDist(a, b));
    assertEquals(similarity, IntVec.getTanimotoDist(b.get(), a.get()));
    assertEquals(1 - similarity, IntVec.getTanimotoDistInv(a, b));
    if (!PIN)
      for (int k : new int[] {1, 128, 32768, 1 << 25}) {
        assertEquals(IntVec.getTanimotoDist(v(2), v(1)), IntVec.getTanimotoDist(v(2 * k), v(k)));
      }
  }

  @Test
  void cosineControl() {
    assertEquals(1, IntVec.getCosine(v(1, 0), v(1, 0)));
    assertEquals(0, IntVec.getCosine(v(1, 0), v(0, 1)));
    assertTrue(Double.isNaN(IntVec.getCosine(v(0), v(1))));
  }

  @Test
  void cosineDirection() {
    assertEquals(PIN ? Double.NaN : -1, IntVec.getCosine(v(1), v(-1)));
    assertEquals(PIN ? 0.2 : 1, IntVec.getCosine(v(3, 4), v(3, 4)));
    assertEquals(PIN ? Math.sqrt(3) / 5 : 0.6, IntVec.getCosine(v(3, 4), v(1, 0)));
    assertEquals(PIN ? Double.NaN : 1, IntVec.getCosine(v(65536), v(65536)));
  }

  @Test
  void deltaControl() {
    // Preserve the square root of the sum of absolute deviations and the sum of cubes.
    assertEquals(Math.sqrt(7), IntVec.manhattanBlockDistance(v(-2, 1), v(1, 5)));
    assertEquals(91, IntVec.cubicDistance(v(1, 5), v(-2, 1)));
  }

  @Test
  void wideDeltas() {
    IntVec a = v(Integer.MIN_VALUE), b = v(Integer.MAX_VALUE);
    double distance = PIN ? 1 : 4294967295d;
    assertEquals(Math.sqrt(distance), IntVec.manhattanBlockDistance(a, b));
    assertEquals(distance * distance * distance, IntVec.cubicDistance(a, b));
    assertEquals(PIN ? Double.NaN : Math.sqrt(2147483648d), IntVec.manhattanBlockDistance(a, v(0)));
    assertEquals(PIN ? -Math.scalb(1., 93) : Math.scalb(1., 93), IntVec.cubicDistance(a, v(0)));
  }

  @Test
  void packedProductControl() {
    IntVec a = v(0x01020304), b = v(0x04030201);
    assertEquals(20, IntVec.multByteWise(a, b));
    assertEquals(20, IntVec.multByteWise(b.get(), a.get()));
    assertEquals(0.5, IntVec.getTanimotoDistInvByteWise(a, b));
    assertEquals(0.5, IntVec.getTanimotoDistInvByteWise(b.get(), a.get()));
  }

  @Test
  void unsignedProducts() {
    for (int lane = 0; lane < 4; lane++)
      for (int count : new int[] {128, 129, 200, 255}) {
        int shift = lane * 8;
        IntVec a = v(count << shift), b = v(1 << shift);
        int value = PIN && lane == 3 ? count - 256 : count;
        assertEquals(value, IntVec.multByteWise(a, b));
        assertEquals(value, IntVec.multByteWise(b.get(), a.get()));
        double distance = 1 - (double) value / (value * value + 1 - value);
        assertEquals(distance, IntVec.getTanimotoDistInvByteWise(a, b));
        assertEquals(distance, IntVec.getTanimotoDistInvByteWise(a.get(), b.get()));
      }
  }

  @Test
  void packedQueryControl() {
    IntVec a = v(0x01020304), b = v(0x04030201);
    assertEquals(0.4, IntVec.getScoreQueryInBaseByteWise(a, b));
    assertEquals(0, IntVec.getScoreQueryInBaseByteWise(a, a));
    assertEquals(0, IntVec.getScoreQueryInBaseByteWise(v(0), b));
    assertEquals(1, IntVec.getScoreQueryInBaseByteWise(a, v(0)));
  }

  @Test
  void unsignedQuery() {
    for (int lane = 0; lane < 4; lane++) {
      IntVec a = v(255 << (lane * 8)), b = v(1 << (lane * 8));
      assertEquals(PIN && lane == 3 ? 0 : 254d / 255, IntVec.getScoreQueryInBaseByteWise(a, b));
      assertEquals(PIN && lane == 3 ? 2 : 0, IntVec.getScoreQueryInBaseByteWise(b, a));
    }
  }

  @Test
  void bitScores() {
    IntVec a = v(1, 7), b = v(3, 3);
    assertEquals(3, IntVec.getOverlap(a, b));
    assertEquals(3, IntVec.getOverlappingBitCount(a.get(), b.get()));
    assertEquals(Math.sqrt(2), IntVec.getEuclidDistBitWise(a, b));
    assertEquals(3d / 5, IntVec.getTanimotoDistBitWise(a, b));
    assertEquals(3d / 5, IntVec.getTanimotoDistBitWise(a.get(), b.get()));
    assertEquals(1 - 3d / 5, IntVec.getTanimotoDistInvBitWise(a, b));
    assertEquals(1 - 3d / 5, IntVec.getTanimotoDistInvBitWise(b.get(), a.get()));
    assertEquals(0, IntVec.getTanimotoDistBitWise(v(1), v(2)));
    assertEquals(0, IntVec.getTanimotoDistBitWise(v(0), v(0)));
    // Characterize the existing mean of per-word fractions, followed by complementation.
    assertEquals(1 - (0.5 + 2d / 3) / 2, IntVec.getScoreFracBitsInCommonBitWise(a, b));
    assertEquals(1 - (1 + 2d / 3) / 2, IntVec.getScoreFracBitsCommonQuery(a, b));
    assertEquals(0.5, IntVec.getScoreFracBitsInCommonBitWise(v(0, 1), v(0, 1)));
    assertEquals(0.5, IntVec.getScoreFracBitsCommonQuery(v(0, 1), v(0, 1)));
  }

  @Test
  void queryBitsControl() {
    assertEquals(0.5, IntVec.getScoreQueryInBaseBitWise(v(3), v(1)));
    assertEquals(0, IntVec.getScoreQueryInBaseBitWise(v(1), v(3)));
    assertEquals(1, IntVec.getScoreQueryInBaseBitWise(v(1), v(2)));
    assertTrue(Double.isNaN(IntVec.getScoreQueryInBaseBitWise(v(0), v(0))));
  }

  @Test
  void queryPopulation() {
    // In both layouts the base contains three of the four query bits.
    for (int padding : new int[] {0, 1, 2}) {
      int[] a = new int[2 + padding], b = new int[2 + padding];
      a[0] = 1;
      a[1] = 7;
      b[0] = 1;
      b[1] = 3;
      double expected = PIN ? (padding == 0 ? 1d / 6 : Double.NaN) : 0.25;
      assertEquals(expected, IntVec.getScoreQueryInBaseBitWise(a, b));
      assertEquals(expected, IntVec.getScoreQueryInBaseBitWise(v(a), v(b)));
    }
    assertEquals(0.25, IntVec.getScoreQueryInBaseBitWise(v(15), v(7)));
  }

  @Test
  void overlapControl() {
    assertEquals(
        (double) (float) (9d / 11),
        IntVec.getSimilarityBytewiseOverlap(new int[] {0x01020300, 4}, new int[] {0x02010300, 4}));
    assertTrue(Double.isNaN(IntVec.getSimilarityBytewiseOverlap(new int[] {0}, new int[] {0})));
  }

  @Test
  void overlapRounding() {
    // 32768 words × four lanes × 128 = 2^24 shared counts. Add 64 isolated units.
    int[] a = new int[32768 + 16];
    Arrays.fill(a, 0, 32768, 0x80808080);
    int[] b = a.clone();
    Arrays.fill(b, 32768, b.length, 0x01010101);
    double expected = (float) (16777216d / (16777216d + 64));
    assertEquals(PIN ? 1d : expected, IntVec.getSimilarityBytewiseOverlap(a, b));
    System.arraycopy(a, 0, a, 16, 32768);
    System.arraycopy(b, 0, b, 16, 32768);
    Arrays.fill(a, 0, 16, 0);
    Arrays.fill(b, 0, 16, 0x01010101);
    assertEquals(expected, IntVec.getSimilarityBytewiseOverlap(a, b));
  }
}
