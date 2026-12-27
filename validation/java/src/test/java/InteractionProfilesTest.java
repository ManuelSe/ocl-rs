import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.descriptor.flexophore.generator.InteractionTypeMap;
import com.actelion.research.chem.interactions.SplineFunction;
import com.actelion.research.chem.interactions.statistics.InteractionDistanceStatistics;
import com.actelion.research.chem.interactions.statistics.InteractionSimilarityTable;
import com.actelion.research.chem.interactions.statistics.InteractionSimilarityTable.InteractionDescriptor;
import com.actelion.research.util.FastSpline;
import java.text.NumberFormat;
import java.util.*;
import org.junit.jupiter.api.Test;

class InteractionProfilesTest {
  @Test
  void firstWell() {
    // (2x - 4.8)^2 - 1.25 rises by more than 0.5 before the deeper second well.
    var f = new SplineFunction();
    f.setOccurencesArray(new int[] {5, 7});
    f.setSplineFunction(
        new FastSpline(
            new double[] {0, 3, 6},
            new FastSpline.Polynome[] {
              new FastSpline.Polynome(new double[] {21.79, -19.2, 4, 0}),
              new FastSpline.Polynome(new double[] {0, -8, 4, 0})
            }));
    assertEquals(-4, f.getFGValue(4)[0]);
    var d = new InteractionDescriptor(f);
    assertEquals(12, d.N);
    assertEquals(2.4, d.optimalDist, 1e-12);
    assertEquals(-1.25, d.optimalStrength, 1e-12);
    var number = NumberFormat.getNumberInstance();
    assertEquals(number.format(2.4) + ":" + number.format(-1.25) + " [12]", d.toString());
    var missing = new InteractionDescriptor(null);
    assertEquals(0, missing.N);
    assertEquals(
        String.format(Locale.getDefault(Locale.Category.FORMAT), "%.1f:%.2f [0]", 0., 0.),
        missing.toString());
    assertEquals(0, missing.dist(missing));
    assertEquals(.5 * (2.1 / 2.9 + 1.25 / 2), missing.dist(d), 1e-12);
    assertEquals(missing.dist(d), d.dist(missing));
    var second = new InteractionDescriptor(null);
    second.optimalDist = 2.4;
    second.optimalStrength = -4;
    assertEquals(.5, d.dist(second), 1e-12);
  }

  private record Well(long observations, double radius, double energy) {
    static Well of(SplineFunction f) {
      if (f == null) return new Well(0, 4.5, 0);
      // Integer grid. Repeated binary64 0.05 additions in OCL include the nominal 4.50 endpoint.
      double best = Double.POSITIVE_INFINITY;
      int index = -1;
      for (int tick = 32; tick <= 90; tick++) {
        double y = f.getSpline().value(tick / 20.0);
        if (best < 0 && y - best > .5) break;
        if (y < best) {
          index = tick;
          best = y;
        }
      }
      return new Well(
          Arrays.stream(f.getOccurencesArray()).asLongStream().sum(), index / 20.0, best);
    }
  }

  private static double distance(Well[] a, Well[] b) {
    long total = 0;
    double radius = 0, depth = 0;
    for (int i = 0; i < a.length; i++) {
      long count = a[i].observations + b[i].observations;
      total += count;
      radius += count * Math.abs(a[i].radius - b[i].radius);
      depth += count * Math.min(2, Math.abs(a[i].energy - b[i].energy));
    }
    assertTrue(total > 0);
    return (radius / 5.8 + depth / 4) / total;
  }

  @Test
  void weightedProfiles() {
    var db = InteractionDistanceStatistics.getInstance();
    var sim = InteractionSimilarityTable.getInstance();
    var ids = db.getAtomKeySet().stream().mapToInt(Integer::intValue).sorted().toArray();
    int n = ids.length;
    assertEquals(80, n);
    var profiles = new Well[n][n];
    var distances = new double[n][n];
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++)
        profiles[i][j] = Well.of(db.getFunction(ids[j], ids[i])); // receptor, ligand
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < n; j++) {
        double expected = distance(profiles[i], profiles[j]);
        distances[i][j] = expected;
        assertEquals(expected, sim.getDistance(ids[i], ids[j]), 2e-12);
      }
    }
    int equalProfiles = 0;
    for (int i = 0; i < n; i++) {
      var near = new TreeSet<Integer>();
      for (int j = 0; j < n; j++) {
        double delta = 0;
        for (int k = 0; k < n; k++) delta += Math.abs(distances[i][k] - distances[j][k]);
        delta /= n;
        double actual = sim.getDissimilarity(ids[i], ids[j]);
        assertEquals(delta, actual, 3e-12);
        assertEquals(actual, sim.getDissimilarity(ids[j], ids[i]));
        if (i == j) assertEquals(0, actual);
        if (i < j && actual == 0) equalProfiles++;
        if (delta < .05) near.add(ids[j]);
      }
      var equivalent = sim.getEquivalentTypes(ids[i], .05);
      assertEquals(near.size(), equivalent.size());
      assertEquals(near, new TreeSet<>(equivalent));
    }
    assertEquals(4, equalProfiles);
  }

  @Test
  void thresholdAndAliases() {
    var sim = InteractionSimilarityTable.getInstance();
    int c = 390, o = 392;
    double threshold = sim.getDissimilarity(c, o);
    assertTrue(threshold > 0);
    assertFalse(sim.getEquivalentTypes(c, threshold).contains(o));
    assertTrue(sim.getEquivalentTypes(c, Math.nextUp(threshold)).contains(o));
    assertEquals(List.of(), sim.getEquivalentTypes(c, 0));
    assertEquals(0, sim.getDistance(c, c | 8192));
    assertEquals(0, sim.getDissimilarity(c, c | 4096));
    assertEquals(
        Set.of(263, 65799, 262407), new HashSet<>(sim.getEquivalentTypes(263, Double.MIN_VALUE)));
    // The flexophore map instead uses inclusive direct similarity and the unmasked types.
    var db = InteractionDistanceStatistics.getInstance();
    var types = db.getAtomTypes();
    assertEquals(107, types.size());
    double cutoff = 1 - sim.getDistance(c, o);
    for (double thresholdSimilarity : new double[] {cutoff, Math.nextUp(cutoff), 1}) {
      var map = new InteractionTypeMap(thresholdSimilarity);
      for (int query : types) {
        var expected = new TreeMap<Integer, Double>();
        for (int partner : types) {
          double value = 1 - sim.getDistance(query, partner);
          if (value >= thresholdSimilarity) expected.put(partner, value);
        }
        var actual = map.getSimilars(query);
        assertEquals(expected.size(), actual.size());
        double previous = 1;
        for (var item : actual) {
          assertTrue(previous >= item.getDouble());
          previous = item.getDouble();
          assertEquals(expected.remove(item.getInt()), item.getDouble());
        }
        assertTrue(expected.isEmpty());
        assertSame(actual, map.getSimilars(query));
      }
    }
  }
}
