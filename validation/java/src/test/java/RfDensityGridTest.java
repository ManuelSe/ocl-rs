import static org.junit.jupiter.api.Assertions.*;

import java.util.Arrays;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.interaction.rf.RFKnowledgeBase;

class RfDensityGridTest {
  // docking-005
  private static final boolean PIN = true;
  private static final double EPS = 1e-12;

  private static RFKnowledgeBase.DensityMapsWithDistances ramp(boolean angle) {
    var kb = RFKnowledgeBase.createEmptyInstance();
    var data = new byte[2][36][36];
    for (int d = 0; d < 2; d++)
      for (int i = 0; i < 36; i++)
        for (int j = 0; j < 36; j++) data[d][i][j] = (byte) (1 + (angle ? i : j));
    kb.setLigandGeometryDensities(1, data, new double[] {-.25, .25}, new double[] {1, 1});
    return kb.getDensityMap(1, true);
  }

  private static double value(
      RFKnowledgeBase.DensityMapsWithDistances map, boolean angle, double radians) {
    return map.getDensity(angle ? radians : 0, angle ? 0 : radians, 0);
  }

  @Test
  void gridCenters() {
    for (boolean angle : new boolean[] {true, false}) {
      var map = ramp(angle);
      assertEquals(PIN ? 1.5 : 1, value(map, angle, 0), EPS);
      assertEquals(PIN ? 1.7 : 1, value(map, angle, Math.toRadians(1)), EPS);
      double left = value(map, angle, Math.nextDown(Math.toRadians(2.5)));
      assertEquals(1, left, EPS);
      assertEquals(PIN ? 2 - 2e-8 : 1, value(map, angle, Math.toRadians(2.5 - 1e-7)), EPS);
      for (int i = 0; i < 36; i++) {
        double r = Math.toRadians(2.5 + i * 5);
        double expected = PIN && i == 1 ? 1 : i + 1;
        assertEquals(expected, value(map, angle, r), EPS);
      }
      double a = angle ? Math.toRadians(7.5) : 0;
      double b = angle ? 0 : Math.toRadians(7.5);
      String details = map.getFullInteractionDetails(a, b, 0);
      assertTrue(details.startsWith(PIN ? "f:1 " : "f:2 "), details);
      assertTrue(details.contains(PIN ? "denS:1 denL:1 " : "denS:2 denL:2 "), details);
    }
  }

  @Test
  void affineFields() {
    var kb = RFKnowledgeBase.createEmptyInstance();
    var data = new byte[2][36][36];
    for (int i = 0; i < 36; i++)
      for (int j = 0; j < 36; j++) {
        data[0][i][j] = (byte) (10 + 2 * i + 3 * j);
        data[1][i][j] = (byte) (45 + 3 * i + 2 * j);
      }
    kb.setProteinGeometryDensities(5, data, new double[] {-.25, .25}, new double[] {10, 25});
    var map = kb.getDensityMap(5, false);
    double[] degrees = {5, 10, 12.75, 82, 100, 175, 178, 180};
    // Distance, weight of long-distance slice, remaining fraction after distance penalty.
    double[][] points = {
      {-.65, 0, 0},
      {-.55, 0, 0},
      {-.45, 0, .5},
      {-.35, 0, 1},
      {-.25, 0, 1},
      {-.125, .25, 1},
      {0, .5, 1},
      {.125, .75, 1},
      {.25, 1, 1},
      {.35, 1, 1},
      {.45, 1, .5},
      {.55, 1, 0},
      {.65, 1, 0}
    };
    for (double a : degrees)
      for (double t : degrees) {
        // Bilinear interpolation reproduces an affine field exactly in each slice.
        double x = (Math.min(a, 177.5) - 2.5) / 5;
        double y = (Math.min(t, 177.5) - 2.5) / 5;
        double shortValue = (10 + 2 * x + 3 * y) / 10;
        double longValue = (45 + 3 * x + 2 * y) / 25;
        for (double[] p : points) {
          double expected = Math.max(.01, p[2] * (shortValue + p[1] * (longValue - shortValue)));
          assertEquals(expected, map.getDensity(Math.toRadians(a), Math.toRadians(t), p[0]), EPS);
        }
      }
  }

  @Test
  void unsignedBytesAndFloor() {
    var kb = RFKnowledgeBase.createEmptyInstance();
    var data = new byte[2][36][36];
    for (var row : data[1]) Arrays.fill(row, (byte) 255);
    kb.setLigandGeometryDensities(2, data, new double[] {0, 1}, new double[] {1, 5});
    var map = kb.getDensityMap(2, true);
    assertEquals(.01, map.getDensity(0, 0, 0));
    assertEquals(25.5, map.getDensity(0, 0, .5));
    assertEquals(51, map.getDensity(Math.PI, Math.PI, 1));
  }
}
