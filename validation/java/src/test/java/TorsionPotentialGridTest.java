import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.conf.BondRotationHelper;
import com.actelion.research.chem.conf.torsionstrain.StatisticalTorsionPotential;
import com.actelion.research.chem.interactions.SplineFunction;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.TestInstance;

@TestInstance(TestInstance.Lifecycle.PER_CLASS)
class TorsionPotentialGridTest {
  // torsion-004. The pin uses a distance grid for discrete angle lookups.
  private static final boolean PIN = true;
  private static final int SIZE = 72;
  private final Map<String, int[]> histograms = new LinkedHashMap<>();
  private final double[] reference = new double[SIZE];
  private StatisticalTorsionPotential db;

  private static int bin(int width, int i) {
    // Fold a full turn onto the stored symmetry sector.
    int period = width == 36 || width == 19 ? 36 : 72;
    int phase = i % period;
    return width == period ? phase : Math.min(phase, period - phase);
  }

  @BeforeAll
  void load() throws IOException {
    Path root = Path.of("../../upstream/openchemlib/src/main/resources/resources/cod");
    var ids = Files.readAllLines(root.resolve("torsionID.txt"));
    var counts = Files.readAllLines(root.resolve("torsionBins.txt"));
    assertEquals(7382, ids.size());
    assertEquals(ids.size(), counts.size());
    var sizes = new TreeMap<Integer, Integer>();
    int zeros = 0, low = 0;
    for (int row = 0; row < ids.size(); row++) {
      String id = ids.get(row);
      int[] input = Arrays.stream(counts.get(row).split(",")).mapToInt(Integer::parseInt).toArray();
      int width =
          switch (id.charAt(id.length() - 1)) {
            case '<', '>' -> 72;
            case '+', '-' -> 36;
            case '=' -> 19;
            default -> 37;
          };
      assertEquals(width, input.length, id);
      sizes.merge(width, 1, Integer::sum);
      assertEquals(127, Arrays.stream(input).max().orElseThrow());
      int[] h = new int[SIZE];
      for (int i = 0; i < SIZE; i++) {
        h[i] = input[bin(width, i)];
        assertTrue(h[i] >= 0);
        if (h[i] == 0) zeros++;
      }
      assertNull(histograms.put(id, h));
      if (Arrays.stream(h).sum() < 500) low++;
    }
    assertEquals(Map.of(19, 793, 36, 234, 37, 3903, 72, 2452), sizes);
    assertEquals(383172, zeros);
    assertEquals(2262, low);
    // Average probabilities, giving each torsion identifier equal weight.
    int[] totals = histograms.values().stream().mapToInt(h -> Arrays.stream(h).sum()).toArray();
    int[][] rows = histograms.values().toArray(int[][]::new);
    for (int i = 0; i < SIZE; i++) {
      var column = new DoubleSummaryStatistics();
      for (int row = 0; row < rows.length; row++)
        column.accept((double) rows[row][i] / totals[row]);
      reference[i] = column.getAverage();
    }
    assertEquals(1, Arrays.stream(reference).sum(), 2e-15);
    db = StatisticalTorsionPotential.getInstance();
  }

  private double potential(int[] h, int sum, int i) {
    return Math.log(reference[i] + .0001) - Math.log((double) h[i] / sum + .0001);
  }

  @Test
  void discreteDegrees() {
    String butane =
        new BondRotationHelper(new SmilesParser().parseMolecule("CCCC")).getTorsionIDs()[0];
    var f = db.getFunction(butane);
    var h = histograms.get(butane);
    int sum = Arrays.stream(h).sum();
    if (PIN) {
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> f.getDiscreteValue(177.5));
      assertEquals(potential(h, sum, 13), f.getDiscreteValue(2.5), 2e-12);
    } else {
      assertEquals(potential(h, sum, 35), f.getDiscreteValue(177.5), 2e-12);
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> f.getDiscreteValue(-.01));
    }
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> f.getDiscreteValue(360));
    for (var e : histograms.entrySet()) {
      int[] counts = e.getValue();
      int total = Arrays.stream(counts).sum();
      var curve = db.getFunction(e.getKey());
      for (int i = 0; i < SIZE; i++) {
        double expected = potential(counts, total, i);
        if (PIN) {
          // Inspect the stored array through the pin's 0.2-unit index conversion.
          assertEquals(expected, curve.getDiscreteValue(.2 * i), 2e-12, e.getKey());
        } else {
          assertEquals(expected, curve.getDiscreteValue(5. * i), 2e-12, e.getKey());
          assertEquals(expected, curve.getDiscreteValue(5. * i + 2.5), 2e-12, e.getKey());
          assertEquals(expected, curve.getDiscreteValue(5. * i + 4.99), 2e-12, e.getKey());
        }
      }
    }
  }

  @Test
  void foldedHistogramsAndMissingKeys() {
    assertSame(db, StatisticalTorsionPotential.getInstance());
    assertEquals(5, StatisticalTorsionPotential.BIN_SIZE);
    assertEquals(.0001, StatisticalTorsionPotential.CHI);
    for (var e : histograms.entrySet()) {
      var f = db.getFunction(e.getKey());
      assertNotNull(f, e.getKey());
      assertSame(f, db.getFunction(e.getKey()));
      assertArrayEquals(e.getValue(), f.getOccurencesArray(), e.getKey());
      assertEquals(Arrays.stream(e.getValue()).sum(), f.getTotalOccurences());
    }
    assertNull(db.getFunction((String) null));
    assertNull(db.getFunction("unknown"));
    // The map is keyed by String. No numerical ID scheme is assumed.
    assertNull(db.getFunction(0L));
    assertNull(db.getFunction(Long.MAX_VALUE));
    var distance = new SplineFunction();
    distance.setDiscreteFunction(new double[] {7, 11, 13});
    assertEquals(7, distance.getDiscreteValue(.099));
    assertEquals(11, distance.getDiscreteValue(.10));
    assertEquals(13, distance.getDiscreteValue(.40));
    assertThrows(ArrayIndexOutOfBoundsException.class, () -> distance.getDiscreteValue(.51));
  }

  @Test
  void fittedPolynomialsAndDiscreteScores() {
    for (var e : histograms.entrySet()) {
      var f = db.getFunction(e.getKey());
      int[] counts = e.getValue();
      int total = Arrays.stream(counts).sum();
      var cubic = f.getSpline();
      double prior = 0;
      for (int i = 0; i < SIZE - 1; i++) {
        // Exact cubic stencil with offsets -1.5, -0.5, 0.5 and 1.5 degrees.
        double x = 5. * (i + 1);
        double a = cubic.value(x - 1.5),
            b = cubic.value(x - .5),
            c = cubic.value(x + .5),
            d = cubic.value(x + 1.5);
        var pair = f.getFGValue(x);
        assertEquals((9 * (b + c) - (a + d)) / 16, pair[0], 2e-12, e.getKey());
        assertEquals((27 * (c - b) - (d - a)) / 24, pair[1], 2e-12, e.getKey());
        double third = d - a - 3 * (c - b);
        // The third derivative jump measures the residual at the left knot.
        double estimate = cubic.value(x - 2.5) + 1.5 * .005 * (third - prior);
        assertEquals(potential(counts, total, i), estimate, 2e-12, e.getKey());
        prior = third;
      }
    }
  }
}
