import static com.actelion.research.calc.VectorSimilarity.*;
import static org.junit.jupiter.api.Assertions.*;

import org.junit.jupiter.api.Test;

class VectorSimilarityAuditTest {
  @Test
  void countOverflow() {
    // similarity-001. Scaling both vectors must preserve the similarity.
    int[] x = {65536}, y = {16384};
    assertEquals(4.0 / 13, getTanimotoSimilarity(new double[] {65536}, new double[] {16384}));
    assertEquals(4.0 / 13, getTanimotoSimilarity(new float[] {65536}, new float[] {16384}));
    assertEquals(-4.0 / 3, getTanimotoSimilarity(x, y));
    assertEquals(-4.0 / 3, getTanimotoSimilarity(y, x));
    assertTrue(Double.isNaN(getTanimotoSimilarity(x, x)));
    assertEquals(1.0, getMinMaxSimilarity(x, x));
    assertEquals(0.25, getMinMaxSimilarity(x, y));
  }

  @Test
  void countControl() {
    // Independent long arithmetic. Even 4 * 46340^2 fits in long.
    for (int scale : new int[] {1, 37, 4096, 11585}) {
      for (int i = 0; i <= 4; i++)
        for (int j = 0; j <= 4; j++) {
          int[] x = {i * scale, (4 - i) * scale}, y = {j * scale, (4 - j) * scale};
          long ab = (long) x[0] * y[0] + (long) x[1] * y[1];
          long gap = (long) (x[0] - y[0]) * (x[0] - y[0]) + (long) (x[1] - y[1]) * (x[1] - y[1]);
          assertEquals((double) ab / (ab + gap), getTanimotoSimilarity(x, y));
          int delta = Math.abs(i - j);
          assertEquals((4.0 - delta) / (4 + delta), getMinMaxSimilarity(x, y));
        }
    }
    assertEquals(1.0, getCosine(new int[] {4, 0}, new int[] {1, 0}));
    assertEquals(0.0, getCosine(new int[] {4, 0}, new int[] {0, 1}));
    assertTrue(Double.isNaN(getTanimotoSimilarity(new int[2], new int[2])));
  }
}
