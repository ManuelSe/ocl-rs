import static com.actelion.research.calc.SelfOrganizedMap.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.*;
import java.util.concurrent.*;
import org.junit.jupiter.api.Test;

class SingletonTrainingTest {
  private static final boolean PIN = true;

  private static class Fixed extends VectorSOM {
    Fixed(int width, int height, int mode) {
      super(width, height, mode);
      setVerbose(false);
      setParameterCount(1);
      setController(
          new SOMController() {
            public int getInputVectorCount() {
              return 2;
            }

            public Object getInputVector(int row) {
              return new double[] {2 * row - 1};
            }
          });
    }

    @Override
    protected Object getRandomVector() {
      return new double[] {11};
    }
  }

  private void exercise(int w, int h) throws Exception {
    var field = SelfOrganizedMap.class.getDeclaredField("mExecutor");
    assertTrue(field.trySetAccessible());
    for (int kernel :
        new int[] {
          cModeNeighbourhoodGaussean, cModeNeighbourhoodMexicanHat, cModeNeighbourhoodLinear
        })
      for (int topology : new int[] {0, cModeTopologyUnlimited})
        for (int fast : new int[] {0, cModeFastBestMatchFinding}) {
          var map = new Fixed(w, h, kernel | topology | fast);
          try {
            map.organize();
            boolean one = w * h == 1;
            // 16 updates per cell. The final winner has a half step scaled by 1/cycles.
            assertEquals(PIN && one ? Double.NaN : 1.0 / (32 * w * h), map.getInfluence()[0][0]);
            if (one)
              assertEquals(
                  PIN ? 11 : weightedSum(), ((double[]) map.getReferenceVector(0, 0))[0], 1e-14);
          } finally {
            var pool = (ExecutorService) field.get(map);
            if (pool != null) {
              pool.shutdownNow();
              assertTrue(pool.awaitTermination(5, TimeUnit.SECONDS));
            }
          }
        }
  }

  // The only node wins all 16 times. Each observation contributes its own
  // weight multiplied by the fraction retained after every later update.
  private static double weightedSum() {
    double sum = 0, retained = 1;
    for (int i = 15; i >= 0; i--) {
      double alpha = (16 - i) / 32.0;
      sum += retained * alpha * (i % 2 == 0 ? -1 : 1);
      retained *= 1 - alpha;
    }
    return sum + 11 * retained;
  }

  @Test
  void singleton() throws Exception {
    exercise(1, 1);
  }

  @Test
  void ordinary() throws Exception {
    exercise(1, 2);
    exercise(2, 1);
    exercise(2, 2);
  }
}
