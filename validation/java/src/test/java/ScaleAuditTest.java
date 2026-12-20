import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.VectorSimilarity;
import com.actelion.research.chem.alignment3d.transformation.*;
import java.util.Random;
import org.junit.jupiter.api.Test;

class ScaleAuditTest {
  // Hamilton product, scalar first. All intermediate products are exact integers here.
  private static double[] mul(double[] a, double[] b) {
    double[] c = {a[0] * b[0], 0, 0, 0};
    for (int i = 1; i <= 3; i++) {
      int j = i % 3 + 1, k = j % 3 + 1;
      c[0] -= a[i] * b[i];
      c[i] = a[0] * b[i] + a[i] * b[0] + a[j] * b[k] - a[k] * b[j];
    }
    return c;
  }

  @Test
  void integerProducts() {
    Random rnd = new Random(318004);

    int bad = 0, badT = 0;
    for (int k = 0; k < 4096; k++) {
      int a = rnd.nextInt(101) - 50,
          b = rnd.nextInt(101) - 50,
          c = rnd.nextInt(101) - 50,
          d = rnd.nextInt(101) - 50;
      double[] p = {0, 3, 4, -2};
      int n = a * a + b * b + c * c + d * d;
      if (n == 0) throw new AssertionError();
      var exp = mul(mul(new double[] {a, b, c, d}, p), new double[] {a, -b, -c, -d});
      var s = new TransformationSequence(new Quaternion(a, b, c, d));
      double[] x = {3, 4, -2};
      s.apply(x);
      for (double component : x) assertTrue(Double.isFinite(component));
      for (int i = 0; i < 3; i++) {
        double diff = Math.abs(x[i] - exp[i + 1] / n);
        if (!(diff < 1e-13)) {
          bad++;
          break;
        }
      }
      int u = 1 + rnd.nextInt(1000000), v = 1 + rnd.nextInt(1000000);
      double t = VectorSimilarity.getTanimotoSimilarity(new int[] {u}, new int[] {v});
      long uv = (long) u * v;
      if (t != ((double) uv / ((long) u * u + (long) v * v - uv))) badT++;
    }
    // Pinned deviations transform-003 and similarity-001. Neither count is a tolerance.
    assertEquals(4096, bad);
    assertEquals(4089, badT);
  }
}
