import static com.actelion.research.calc.SelfOrganizedMap.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.*;
import java.awt.Point;
import java.io.*;
import java.util.concurrent.*;
import org.junit.jupiter.api.*;

class QuickAfterReadTest {
  private static final boolean PIN = true;
  private final VectorSOM map =
      new VectorSOM() {
        private int count;

        @Override
        protected Object getRandomVector() {
          // The last node wins every training step. No random tie-breaking.
          return new double[] {++count == 4 ? 1 : 1000000};
        }
      };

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

  void read(int mode, int side) throws Exception {
    map.setVerbose(false);
    StringBuilder s =
        new StringBuilder(
            "<width=\""
                + side
                + "\">\n<height=\""
                + side
                + "\">\n<creationMode=\""
                + mode
                + "\">\n");
    for (int y = 0; y < side; y++)
      for (int x = 0; x < side; x++)
        s.append("<reference[" + x + "][" + y + "]=\"" + (2 * x + 4 * y) + "\">\n");
    s.append("<meanParameter=\"0\">\n<standardDeviation=\"1\">\n");
    map.read(new BufferedReader(new StringReader(s.toString())));
  }

  void train() {
    map.setVerbose(false);
    map.initializeReferenceVectors(2, 2, cModeNeighbourhoodLinear | cModeFastBestMatchFinding);
    map.setParameterCount(1);
    map.setController(
        new SOMController() {
          public int getInputVectorCount() {
            return 2;
          }

          public Object getInputVector(int row) {
            return new double[] {2 * row - 1};
          }
        });
    map.organize();
  }

  @Test
  void restored() throws Exception {
    for (int mode :
        new int[] {
          cModeFastBestMatchFinding,
          0,
          cModeTopologyUnlimited,
          cModeTopologyUnlimited | cModeFastBestMatchFinding
        }) {
      read(mode, 2);
      double[] query = {4.25};
      assertEquals(new Point(0, 1), map.findBestMatchLocation(query));
      if (PIN)
        assertThrows(NullPointerException.class, () -> map.findBestMatchLocationQuickly(query));
      else assertEquals(new Point(0, 1), map.findBestMatchLocationQuickly(query));
    }
    train();
    read(cModeFastBestMatchFinding, 1);
    double[] query = {1};
    if (PIN)
      assertThrows(
          ArrayIndexOutOfBoundsException.class, () -> map.findBestMatchLocationQuickly(query));
    else assertEquals(new Point(0, 0), map.findBestMatchLocationQuickly(query));
  }

  @Test
  void trained() {
    train();
    assertNull(map.findBestMatchLocationQuickly(null));
    for (int sign : new int[] {-1, 1}) {
      assertEquals(new Point(1, 1), map.findBestMatchLocation(new double[] {sign}));
      assertEquals(new Point(1, 1), map.findBestMatchLocationQuickly(new double[] {sign}));
    }
  }
}
