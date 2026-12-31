import static com.actelion.research.calc.SelfOrganizedMap.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.*;
import java.awt.Point;
import java.io.*;
import java.util.concurrent.*;
import org.junit.jupiter.api.*;

class ThinMapTest {
  private static final boolean PIN = true;
  private final VectorSOM map = new VectorSOM();
  private static final double STEP = 0.5 / Math.sqrt(3);

  @AfterEach
  void close() throws Exception {
    var field = SelfOrganizedMap.class.getDeclaredField("mExecutor");
    assertTrue(field.trySetAccessible());
    var pool = (ExecutorService) field.get(map);
    if (pool != null) {
      pool.shutdownNow();
      assertTrue(pool.awaitTermination(5, TimeUnit.SECONDS));
    }
  }

  void read(int nx, int ny, int mode) throws Exception {
    map.setVerbose(false);
    StringBuilder s =
        new StringBuilder(
            "<width=\"" + nx + "\">\n<height=\"" + ny + "\">\n<creationMode=\"" + mode + "\">\n");
    for (int y = 0; y < ny; y++)
      for (int x = 0; x < nx; x++)
        s.append("<reference[" + x + "][" + y + "]=\"" + (4 * (x + y)) + "\">\n");
    s.append("<meanParameter=\"0\">\n<standardDeviation=\"1\">\n");
    map.read(new BufferedReader(new StringReader(s.toString())));
  }

  @Test
  void oneAxis() throws Exception {
    for (int mode : new int[] {0, cModeNeighbourhoodLinear, cModeFastBestMatchFinding})
      for (int nx = 1; nx <= 3; nx++)
        for (int ny = 1; ny <= 3; ny++) {
          if (nx > 1 && ny > 1) continue;
          read(nx, ny, mode);
          for (int side : new int[] {0, 1}) {
            int x = side * (nx - 1), y = side * (ny - 1);
            int sign = 1 - 2 * side;
            double[] q = {4 * (x + y) + sign};
            assertEquals(new Point(x, y), map.findBestMatchLocation(q));
            if (PIN)
              assertThrows(
                  ArrayIndexOutOfBoundsException.class, () -> map.findExactMatchLocation(q));
            else
              assertArrayEquals(
                  new double[] {nx == 1 ? 0 : x + sign * STEP, ny == 1 ? 0 : y + sign * STEP, 1},
                  map.findExactMatchLocation(q),
                  1e-14);
          }
        }
  }

  @Test
  void ordinaryAndWrapped() throws Exception {
    read(2, 2, 0);
    assertArrayEquals(
        new double[] {STEP, STEP, 1}, map.findExactMatchLocation(new double[] {1}), 1e-14);
    for (int axis = 0; axis < 2; axis++) {
      read(1 + axis, 2 - axis, cModeTopologyUnlimited);
      // Both neighbours on the other axis are the same node.
      assertArrayEquals(new double[] {0, 0, 1}, map.findExactMatchLocation(new double[] {1}));
      read(1 + axis, 2 - axis, 0);
      assertArrayEquals(
          new double[] {axis, 1 - axis, 0}, map.findExactMatchLocation(new double[] {4}));
    }
  }
}
