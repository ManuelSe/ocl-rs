import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.classification.PrecisionAndRecall;
import java.util.List;
import org.junit.jupiter.api.Test;

class ClassificationAuditTest {
  private static void counts(PrecisionAndRecall m, int tp, int tn, int fp, int fn) {
    assertEquals(tp, m.getTruePositive());
    assertEquals(tn, m.getTrueNegative());
    assertEquals(fp, m.getFalsePositive());
    assertEquals(fn, m.getFalseNegative());
    assertEquals(tp + tn + fp + fn, m.getSum());
  }

  @Test void shortBinaryTables() {
    for (int tp = 0; tp <= 8; tp++)
      for (int tn = 0; tn <= 8; tn++)
        for (int fp = 0; fp <= 8; fp++)
          for (int fn = 0; fn <= 8; fn++) {
            var m = new PrecisionAndRecall(tp, tn, fp, fn);
            counts(m, tp, tn, fp, fn);
            int n = tp + tn + fp + fn;
            assertEquals(tp == 0 ? 0 : tp / (double)(tp + fp), m.calculatePrecision());
            assertEquals(tp == 0 ? 0 : tp / (double)(tp + fn), m.calculateRecall());
            assertEquals(n == 0 ? Double.NaN : 1 - (fp + fn) / (double)n, m.calculateAccuracy(), 2e-16);
            double f1 = tp == 0 ? 0 : 2.0 * tp / (2 * tp + fp + fn);
            assertEquals(f1, m.calculateHarmonicMean(), 5e-16);
            // Expected discordance across all ordered pairs of observations.
            int d = (tp + fn) * (tn + fn) + (tp + fp) * (tn + fp);
            double kappa = d == 0 ? Double.NaN : 2.0 * (tp * tn - fp * fn) / d;
            assertEquals(kappa, m.calculateCohensKappa(), 3e-15);
            var transposed = new PrecisionAndRecall(tp, tn, fn, fp);
            assertEquals(m.calculatePrecision(), transposed.calculateRecall());
            assertEquals(m.calculateHarmonicMean(), transposed.calculateHarmonicMean());
            assertEquals(m.calculateCohensKappa(), transposed.calculateCohensKappa());
          }
  }

  @Test void accumulationAndParsing() {
    var a = new PrecisionAndRecall();
    for (String tag : List.of("TN", "FP", "FN", "TN", "TP", "FN", "FN")) a.parse2PrecisionAndRecall(tag);
    counts(a, 1, 2, 1, 3);
    assertThrows(RuntimeException.class, () -> a.parse2PrecisionAndRecall("tp"));
    assertThrows(RuntimeException.class, () -> a.parse2PrecisionAndRecall(null));
    counts(a, 1, 2, 1, 3);
    var b = new PrecisionAndRecall();
    b.setTruePositive(3);
    b.setTrueNegative(1);
    b.setFalsePositive(1);
    b.setFalseNegative(0);
    a.add(b);
    counts(a, 4, 3, 2, 3);
    counts(b, 3, 1, 1, 0);
    b.add(b);
    counts(b, 6, 2, 2, 0);
    assertEquals(6, b.truePositive);
    assertEquals(2, b.trueNegative);
    assertEquals(2, b.falsePositive);
    assertEquals(0, b.falseNegative);
  }

  @Test void meanOverTables() {
    var a = new PrecisionAndRecall(1, 1, 0, 0);
    var b = new PrecisionAndRecall(0, 2, 5, 1);
    assertEquals(0.5, PrecisionAndRecall.getHarmonicMean(List.of(a, b)));
    a.add(b);
    assertEquals(0.25, a.calculateHarmonicMean());
    assertTrue(Double.isNaN(PrecisionAndRecall.getHarmonicMean(List.of())));
    var balanced = new PrecisionAndRecall(1, 1, 1, 1);
    assertEquals("Accuracy 0.500, precision 0.500, recall 0.500, F1 0.500, Cohens' kappa 0.000\n"
        + "True positive 1\nTrue negative 1\nFalse positive 1\nFalse negative 1", balanced.toString());
  }
}
