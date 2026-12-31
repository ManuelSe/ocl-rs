import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.alignment3d.PheSAAlignmentOptimizer;
import com.actelion.research.chem.alignment3d.PheSAAlignmentOptimizer.AlignmentResult;
import com.actelion.research.chem.alignment3d.PheSAAlignmentOptimizer.PheSASetting;
import com.actelion.research.chem.phesa.*;
import java.lang.reflect.Method;
import java.util.List;

/** Secondary diagnostics on combined builds. Keep both original assertions in the full run. */
public final class LineEffects {
  private static Method fixture(Class<?> owner, String name, Class<?>... types) throws Exception {
    Method m = owner.getDeclaredMethod(name, types);
    m.setAccessible(true);
    return m;
  }

  private static double delta(double[] a, double[] b) {
    assertEquals(a.length, b.length);
    double high = 0;
    for (int i = 0; i < a.length; i++) {
      assertTrue(Double.isFinite(a[i]) && Double.isFinite(b[i]));
      high = Math.max(high, Math.abs(a[i] - b[i]));
    }
    return high;
  }

  public static void main(String[] args) throws Exception {
    var search = FlexibleSearchAuditTest.class;
    var delivered = fixture(search, "delivered", int.class);
    var replay = fixture(search, "replay", int.class, boolean.class);
    for (int n : new int[] {3, 5}) {
      var observed = (double[]) delivered.invoke(null, n);
      var wrong = (double[]) replay.invoke(null, n, true);
      var expected = (double[]) replay.invoke(null, n, false);
      System.out.println(
          "chain " + n + " " + delta(observed, expected) + " " + delta(observed, wrong));
      assertArrayEquals(expected, observed, 1e-9);
    }
    var shape = ShapeOptimizerTest.class;
    var settings = fixture(shape, "settings", int.class, int.class, boolean.class);
    var cloud = fixture(shape, "tetrahedron", double.class, double.class);
    var score =
        fixture(shape, "score", ShapeVolume.class, ShapeVolume.class, AlignmentResult.class);
    for (double stretch :
        new double[] {1., 1.03, 1.05, 1.075, 1.09, 1.10, 1.11, 1.12, 1.13, 1.14, 1.15, 1.20}) {
      var s = (PheSASetting) settings.invoke(null, 2, 0, false);
      s.setPpWeight(0);
      var ref = (ShapeVolume) cloud.invoke(null, 1., 0.);
      var fits =
          List.of(
              (ShapeVolume) cloud.invoke(null, stretch, 0.),
              (ShapeVolume) cloud.invoke(null, 1., .5));
      var results = PheSAAlignmentOptimizer.createAlignmentSolutions(List.of(ref), fits, s, null);
      assertEquals(2, results.size());
      boolean[] seen = new boolean[2];
      for (var sol : results) {
        int index = sol.getConformerIndex();
        assertFalse(seen[index]);
        seen[index] = true;
        double exact = (double) score.invoke(null, ref, fits.get(index), sol);
        double actual = sol.getSimilarity();
        assertTrue(Double.isFinite(actual) && Double.isFinite(exact));
        assertEquals(exact, actual, 5.1e-5);
        System.out.println("cloud " + stretch + " " + index + " " + exact + " " + actual);
      }
    }
  }
}
